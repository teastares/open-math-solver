"""从第 194、196、211 轮归档核查固定 CHOLMOD AAT 超节点的精确复用机会。

从仓库根目录运行，使用 --output 指定一个新的复算输出。
本脚本只读取既有归档并估算工作量，无求解器调用。
"""

import argparse
import collections
import gzip
import hashlib
import json
import struct
import zipfile
from pathlib import Path

parser = argparse.ArgumentParser(description=__doc__)
parser.add_argument("--repo-root", type=Path, default=Path.cwd())
parser.add_argument("--output", type=Path, required=True)
args = parser.parse_args()

root = args.repo_root.resolve() / "knowledge/experiments/data"
archive194 = root / "2026-12-03-aat-epoch-observation"
archive196 = root / "2026-12-03-aat-block-observation"
archive211 = root / "2026-12-04-aat-separator-ordering"
a = archive194 / "evidence/observation"
b = archive196 / "evidence/observation"
c = archive211 / "evidence/capture"

MANIFEST_HASHES = {
    archive194: "d70f3249ca39a55d137e92c3a70eea708b1c74b6d1ca5d98b3a48488026f3f68",
    archive196: "6d522d47bc21870ef49ddf0fb417d4cfa70543d6f48551401197022954d896c6",
    archive211: "14a9d7ad06a0b5be1c2eeba95a2e35f16a89ce5db8977cc58a3cf4f785da9ef8",
}
manifests = {}
for archive, expected in MANIFEST_HASHES.items():
    raw = (archive / "manifest.json").read_bytes()
    assert hashlib.sha256(raw).hexdigest() == expected
    manifests[archive] = json.loads(raw)

inputs = {}

def verify_input(archive, path, raw):
    member = path.relative_to(archive).as_posix()
    entry = manifests[archive]["files"][member]
    expected = entry["sha256"]
    assert len(raw) == entry["bytes"] and hashlib.sha256(raw).hexdigest() == expected
    inputs[path.relative_to(root).as_posix()] = expected

def load_verified(archive, path):
    raw = path.read_bytes()
    verify_input(archive, path, raw)
    return json.loads(gzip.decompress(raw) if path.suffix == ".gz" else raw)

def side(archive, directory, record):
    path = directory / "sidecars" / (Path(record["sidecar_path"]).name + ".gz")
    packed = path.read_bytes()
    verify_input(archive, path, packed)
    raw = gzip.decompress(packed)
    assert hashlib.sha256(raw).hexdigest() == record["sidecar_sha256"]
    return list(map(json.loads, raw.splitlines()))

def closure(first,parent,cols):
    # 矩形列的最小行在超节点消去树中可达该列的全部结构支撑，下文逐列核对。
    dirty=set()
    for j in cols:
        s=first[j]
        while s>=0 and s not in dirty:
            dirty.add(s)
            s=parent[s]
    return dirty
def layout(q):
    start,row=q['starts'],q['rows']
    sup,pi,ls=q['super'],q['pi'],q['s']; k=len(sup)-1
    owner=[s for s in range(k) for _ in range(sup[s+1]-sup[s])]
    first=[owner[row[x]] if x<y else -1 for x,y in zip(start,start[1:])]
    parent=[-1]*k; potrf=[0]*k; trsm=[0]*k; update=[0]*k; xsize=[0]*k; nsyrk=ngemm=0
    for s in range(k):
        w=sup[s+1]-sup[s]; l,r=pi[s]+w,pi[s+1]
        assert ls[pi[s]:l]==list(range(sup[s],sup[s+1]))
        xsize[s]=w*(r-pi[s])
        assert q['px'][s+1]-q['px'][s]==xsize[s]
        # 用整数计算，计数单位是浮点运算估算量的三倍。
        potrf[s]=w**3; trsm[s]=3*(r-l)*w*w
        if l<r: parent[s]=owner[ls[l]]
        while l<r:
            target=owner[ls[l]]
            assert s<target
            h=l+1
            while h<r and owner[ls[h]]==target: h+=1
            u,t=h-l,r-h
            update[target]+=3*w*u*(u+1+2*t)
            nsyrk+=1; ngemm+=t>0
            l=h
    for j,(x,y) in enumerate(zip(start,start[1:])):
        if x==y: continue
        anc=closure(first,parent,[j])
        assert all(owner[i] in anc for i in row[x:y]),(j,x,y)
    return first,parent,(potrf,trsm,update,xsize),nsyrk,ngemm
def capture(z,e,q):
    raw=z.read(e['input'].removeprefix('inputs/'))
    assert hashlib.sha256(raw).hexdigest()==e['input_sha256']
    capture_hashes[e['input']] = e['input_sha256']
    magic,n,m,k,t=struct.unpack_from('<8s4Q',raw)
    assert (magic,n,m,k,t)==(b'R211NUM1',q['dimension'],len(q['starts'])-1,len(q['rows']),e['epoch'])
    p=40; r=p+8*(m+1); v=r+8*k
    assert struct.unpack_from(f'<{m+1}q',raw,p)==tuple(q['starts'])
    assert struct.unpack_from(f'<{k}q',raw,r)==tuple(q['rows'])
    assert len(raw)==v+8*k+24*n
    return raw[v:v+8*k]
s194=load_verified(archive194,a/'summary.json.gz')['models']
s196=load_verified(archive196,b/'summary.json.gz')['models']
s211=load_verified(archive211,c/'summary.json')['rows']
allstats=collections.Counter(); models=[]; samples=[]
capture_hashes = {}
captured_archive = c / 'actual-numeric-inputs.zip'
verify_input(archive211, captured_archive, captured_archive.read_bytes())
with zipfile.ZipFile(captured_archive) as z:
    for l,r,p in zip(s194,s196,s211,strict=True):
        assert l['model_index']==r['model_index']==p['model_index'] and l['model_sha256']==r['model_sha256']
        assert Path(l['input']).name==p['model'] and l['analysis_eligible']==r['analysis_eligible']
        if not l['analysis_eligible']: continue
        ls,*le=side(archive194,a,l); rs,*re=side(archive196,b,r)
        assert ls['type']==rs['type']=='structure' and ls['xsize']==rs['xsize'] and ls['dimension']==rs['dimension']
        assert len(le)==len(re)==l['sidecar_successful_epochs']==r['sidecar_successful_epochs']
        starts=rs['starts']; assert [rs['rows'][u] if u<v else -1 for u,v in zip(starts,starts[1:])]==ls['columns']
        assert ls['parent']==rs['parent']
        first,parent,parts,nsyrk,ngemm=layout(rs); totals=tuple(map(sum,parts)); total=sum(totals[:3])
        stats=collections.Counter(models=1,epochs=len(le),syrk=len(le)*nsyrk,gemm=len(le)*ngemm)
        for k,j in zip(('potrf','trsm','update','xsize'),totals): stats[k+'_total']=j*len(le)
        for i,(u,v) in enumerate(zip(le,re)):
            assert u['type']==v['type']=='epoch' and u['epoch']==v['epoch']==i
            t=v['numeric_seconds']; stats['window']+=t
            if i==0: continue
            stats['pairs']+=1; stats['columns']+=len(first)
            fields=('ratios','ray_drifts','sign_flips','zero_changes','negative_ratio')
            values=list(zip(*(u[k] for k in fields),strict=True))
            assert len(values)==len(first)
            # 比值和偏差是舍入后的记录，也不含有符号零的翻转，只能判断列可能未变。
            changed=[j for j,(r,d,s,o,n) in enumerate(values) if not(d==0 and s==0 and o==0 and ((r==1 and n is False) or(r is None and n is None)))]
            dirty=closure(first,parent,changed)
            saved=[sum(x for j,x in enumerate(part) if j not in dirty) for part in parts]
            saved_total=sum(saved[:3]); clean=len(parent)-len(dirty)
            stats['maybe_clean_columns']+=len(first)-len(changed)
            stats['panels']+=len(parent); stats['maybe_clean_panels']+=clean; stats['with_clean_panels']+=clean>0
            stats['three_flops_saved']+=saved_total; stats['weighted']+=t*saved_total/total
            for k,j,d in zip(('potrf','trsm','update','xsize'),saved,totals):
                stats[k+'_saved']+=j
                if d: stats[k+'_weighted']+=t*j/d
        previous=None
        for e in sorted(p['pairs'],key=lambda e:e['epoch']):
            assert e['instance']==0
            raw=capture(z,e,rs)
            if previous is not None:
                oldepoch,old=previous
                dirty=closure(first,parent,[j for j,(u,v) in enumerate(zip(starts,starts[1:])) if raw[8*u:8*v]!=old[8*u:8*v]])
                saved=sum(x for part in parts[:3] for j,x in enumerate(part) if j not in dirty)
                samples.append((p['model'],oldepoch,e['epoch'],saved/total,saved,total))
            previous=e['epoch'],raw
        allstats.update(stats)
        models.append({'model': p['model'], 'model_sha256': l['model_sha256'],
                       'r194_uncompressed_sidecar_sha256': l['sidecar_sha256'],
                       'r196_uncompressed_sidecar_sha256': r['sidecar_sha256'],
                       'metrics': stats})

assert allstats["models"] == 90 and allstats["epochs"] == 1908 and allstats["pairs"] == 1818
assert len(capture_hashes) == 236 and len(samples) == 146

denominators = ("potrf_total", "trsm_total", "update_total")
receipt = {
    "reference_rounds": [194, 196, 211],
    "solver_runs": 0,
    "benchmark_result": False,
    "source_sha256": hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),
    "archive_manifest_sha256": {archive.name: sha for archive, sha in MANIFEST_HASHES.items()},
    "archive_input_sha256": inputs,
    "r211_numeric_member_sha256": capture_hashes,
    "adjacent_legacy_eligible_columns_are_optimistic": True,
    "nonadjacent_exact_samples_do_not_establish_adjacent_equality": True,
    "r194_signed_zero_change_unobservable": True,
    "r196_success_window_weighting_includes_first_epoch_that_cannot_reuse": True,
    "modeled_flop_units_in_aggregate": "three_times_flops",
    "modeled_costs": {
        "dense_panel_potrf": "w^3/3 for width w",
        "tail_trsm": "t*w^2 for tail row count t and width w",
        "descendant_update": "w*h*(h+1+2*t) for source width w, target top h and remaining t",
    },
    "adjacent_proxy": {
        "aggregate": allstats,
        "total_modeled_flops": sum(allstats[k] for k in denominators) / 3,
        "skippable_modeled_flop_share": allstats["three_flops_saved"] / sum(allstats[k] for k in denominators),
        "weighted_skippable_share": allstats["weighted"] / allstats["window"],
        "modeled_parts_weighted_shares": {
            k: allstats[k + "_weighted"] / allstats["window"]
            for k in ("potrf", "trsm", "update", "xsize")
        },
        "models": models,
    },
    "nonadjacent_bitwise": {
        "pairs": len(samples),
        "pairs_with_skippable_flops": sum(row[3] > 0 for row in samples),
        "skippable_modeled_flop_share": sum(row[4] for row in samples) / sum(row[5] for row in samples),
        "comparisons": [{
            "model": model, "from_epoch": first, "to_epoch": last,
            "skippable_flop_share": ratio, "skippable_three_flops": saved, "modeled_three_flops": total
        } for model, first, last, ratio, saved, total in samples],
    },
}
output = args.output.resolve()
if not output.parent.is_dir():
    raise SystemExit("复算输出目录不存在。")
with output.open("x", encoding="utf-8", newline="\n") as stream:
    json.dump(receipt, stream, ensure_ascii=False, indent=2, allow_nan=False)
    stream.write("\n")
print(output)
print(f"相邻代可复用面板上界 {allstats['maybe_clean_panels']}/{allstats['panels']}")
print(f"非相邻逐位采样中可以省去运算的对数 {receipt['nonadjacent_bitwise']['pairs_with_skippable_flops']}/{len(samples)}")
