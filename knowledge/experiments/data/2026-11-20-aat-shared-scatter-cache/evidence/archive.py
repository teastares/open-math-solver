"""先验证并冻结候选证据，再核对明确事后恢复；不修改原计划或执行求解。"""
import argparse
import gzip
from hashlib import file_digest,sha256
import json
from pathlib import Path
from shutil import copyfileobj
from tempfile import TemporaryDirectory
import sys

sys.dont_write_bytecode=True
import campaign
import report
ROOT=Path(__file__).resolve().parent
REPO=campaign.REPO
NAME="2026-11-20-aat-shared-scatter-cache"
PRECHECK=ROOT/"archive-precheck.json"
BINARY_SUFFIXES={".exe",".dll",".obj",".pdb",".lib",".a",".so",".pyc"}
BATCHES=(("public","plan.json","summary-reanalyzed.json","public-guard.json","public-run.log"),)

def require(value,message):
    if not value:raise ValueError(message)
def sha(path):
    with Path(path).open("rb") as stream:return file_digest(stream,"sha256").hexdigest()
def read(path):return json.loads(Path(path).read_text(encoding="utf-8-sig"))
def data(value):return (json.dumps(value,ensure_ascii=False,indent=2,allow_nan=False)+"\n").encode("utf-8")
def save_new(path,value):
    with Path(path).open("xb") as stream:stream.write(data(value))
def logical_sha(path):
    with gzip.open(path,"rb") as stream:return file_digest(stream,"sha256").hexdigest()

def prepare():
    require(not PRECHECK.exists(),"恢复前预检记录已存在，不覆盖")
    prior,b,p,compare=campaign.services(REPO)
    parent,groups,eq,protected=campaign.references(REPO,prior,b,p,compare)
    services=prior,b,p,compare,parent,groups,eq,protected
    first=report.load_batch(*BATCHES[0][:4],services)
    require(first["summary"]["adoption_gate_pass"] is False and not first["summary"]["issues"] and
            first["summary"]["default_history_exact_pairs"]=={"baseline":182,"candidate":182} and
            first["summary"]["r180_default_history_exact_pairs"]=={"baseline":182,"candidate":182},
            "必须保存首批完整失败采用门及双方双历史原件")
    require(not (ROOT/"confirmation").exists() and not (ROOT/"confirmation-plan.json").exists() and
            not (ROOT/"official").exists(),"首批不过门不能反序或正式500")
    closeout=read(ROOT/"closeout.json")
    require(closeout["public_runs"]==546 and closeout["adoption_gate_pass"] is False
            and closeout["production_published"] is False
            and closeout["candidate_executable"]==first["candidate_sha"],"完整首批结项不符")
    require((ROOT/"report.md").read_text(encoding="utf-8")==report.render([("首批",first)]),"报告不能由原件复现")
    locks={};outputs={};plans=[]
    for names,batch in zip(BATCHES,(first,),strict=True):
        folder,plan_name,replay_name,guard_name,log_name=names
        plan=read(ROOT/plan_name);plans.append(plan)
        for name,digest in plan["protected"].items():
            require(name not in locks or locks[name]==digest,"保护输入出现冲突 "+name)
            locks[name]=digest
        guard=read(ROOT/guard_name);log=(ROOT/log_name).read_text(encoding="utf-8-sig")
        require(f"已持有 {len(guard['protected'])} 个冻结可执行文件的只读共享句柄" in log
                and "546/546" in log and "Traceback " not in log,"批次或只读保全没有完整结束")
        for name in (plan_name,folder+"/runs.jsonl",folder+"/summary.json",replay_name,guard_name,log_name):outputs[name]=sha(ROOT/name)
    for name in ("report.md","closeout.json","pair-diagnostics.json","build-proof.json"):
        outputs[name]=sha(ROOT/name)
    for name in ("public-freeze.json","public-terminal.json","analyze.log","report.log"):
        require((ROOT/name).is_file(),"终态材料缺失 "+name)
        outputs[name]=sha(ROOT/name)
    terminal=read(ROOT/"public-terminal.json")
    require(terminal["wrapper_exit_code"]==0 and terminal["plan_sha256"]==first["hashes"]["plan"] and
            len(locks)==1573,"完整终态或全部1573冻结项不符")
    source=first["source_sha"]
    require(len(source)==147,"候选实际源清单不是147项")
    for name,digest in source.items():
        require(sha(ROOT/"source-initial"/name)==digest==sha(REPO/name),"候选初始147快照与恢复前源码不符 "+name)
    build=read(ROOT/"build-proof.json")
    require(build["source_sha256"]==source,"候选构建清单不一致")
    generated={}
    for name,digest in build["generated_source_sha256"].items():
        original=(REPO/"build/release/solver-cholmod-aat"/name).resolve(strict=True)
        target=ROOT/"generated"/name
        require(sha(original)==digest,"恢复前生成C源不符")
        require(sha(target)==digest,"构建时生成C快照不符")
        generated[str(original)]={"snapshot":str(target.relative_to(ROOT)),"sha256":digest}
    baseline=read(ROOT/"before.json")["parent_source_sha256"]
    require(len(baseline)==145 and baseline==read(REPO/campaign.R181/"evidence/source-manifest.json")["frozen_plan_source_sha256"],"原R181源身份不符")
    restored=sorted(name for name,digest in source.items() if name in baseline and baseline[name]!=digest)
    removed=sorted(set(source)-set(baseline))
    require(set(restored)=={"src/normal_cholesky.cpp","third_party/cholmod/aat_suffix.cmake","CMakeLists.txt"}
            and set(removed)=={"include/solver/detail/cholmod_aat_shared_scatter.hpp","tests/test_cholmod_aat_shared_scatter.cpp"},"恢复范围超出3旧文件+2新增")
    exceptions={str((REPO/name).resolve()) for name in restored+removed}
    exceptions.update(generated)
    exceptions.add(str((REPO/"build/release/solver.exe").resolve()))
    record=dict(round=182,prepared_before_restore=True,public_processes=546,formal_500_processes=0,
        source_sha256=source,candidate_executable_sha256=first["candidate_sha"],baseline_executable_sha256=campaign.BASELINE_SHA,
        restoration_expected_source_sha256=baseline,restored_sources=restored,removed_sources=removed,
        protected=locks,scored_and_terminal_files=outputs,intentional_post_terminal_exceptions=sorted(exceptions),
        generated_candidate_sources=generated,candidate_snapshot_directory="source-initial",
        first_gate_pass=False,confirmation_started=False,
        summaries={names[0]:batch["summary"] for names,batch in zip(BATCHES,(first,),strict=True)},
        reason="恢复发生在首546完整终态、1573保护核对与逐条离线复算之后；147候选快照复用测前source-initial原件，不改计划、记录或失败费用。")
    save_new(PRECHECK,record)
    print(json.dumps(dict(prepared=True,precheck_sha256=sha(PRECHECK),candidate_source_files=147,public_processes=546,protected_items=len(locks),solver_processes_added=0)))

def validate_restoration(pre):
    proof=read(ROOT/"restoration-proof.json")
    expected=pre["restoration_expected_source_sha256"]
    require(proof["passed"] is True and proof["source_sha256"]==expected and len(expected)==145,"恢复145源清单不符")
    for name,digest in expected.items():require(sha(REPO/name)==digest,"恢复生产源码不符 "+name)
    for name in pre["removed_sources"]:require(not (REPO/name).exists(),"新增源未移除 "+name)
    action=read(ROOT/"restore-action.json")
    require(action["passed"] is True and action["parent_source_sha256"]==expected
            and set(action["added_removed"])==set(pre["removed_sources"])
            and set(action["changed_restored"])==set(pre["restored_sources"]),"恢复范围旁录不符")
    require(proof["standard_executable_sha256"]==campaign.BASELINE_SHA==sha(REPO/"build/release/solver.exe")
            and proof["candidate_executable_sha256"]==pre["candidate_executable_sha256"]
            and proof["ctest"]["passed"]==proof["ctest"]["total"]==24 and proof["public_solves_added"]==0,
            "恢复程序、24CTest或零新增公开过程不符")
    for name in ("restore-build.log","restore-ctest.log","restore-ctest-detail.log","restored-standard-smoke.json","restored-standard-smoke-raw.jsonl"):
        require((ROOT/name).is_file(),"恢复材料缺失 "+name)
    require("100% tests passed out of 24" in (ROOT/"restore-ctest.log").read_text(encoding="utf-8-sig"),"恢复CTest日志不完整")
    build,tests=read(ROOT/"restore-build-result.json"),read(ROOT/"restore-ctest-result.json")
    rebuilt=ROOT/"solver-r182-restored-rebuild.exe"
    require(build["returncode"]==tests["returncode"]==0 and build["source_unchanged"] and tests["source_unchanged"]
            and sha(rebuilt)==proof["restored_rebuild_executable_sha256"]==build["standard_sha256"]==tests["standard_sha256"],"恢复重建件或真实退出码不符")
    smoke=read(ROOT/"restored-standard-smoke.json")
    raw=[json.loads(line) for line in (ROOT/"restored-standard-smoke-raw.jsonl").read_text(encoding="utf-8").splitlines()]
    require(smoke["passed"] and smoke["fixture_runs"]==len(raw)==2 and smoke["records"]==raw
            and all(row["returncode"]==0 and row["solver_sha256"]==campaign.BASELINE_SHA for row in raw),"恢复标准夹具原件不符")
    return proof

def collect():
    pre=read(PRECHECK)
    require(pre["round"]==182 and pre["prepared_before_restore"] is True,"缺少恢复前完整预检")
    for name,digest in pre["scored_and_terminal_files"].items():require(sha(ROOT/name)==digest,"原评分或终态记录变化 "+name)
    exceptions=set(pre["intentional_post_terminal_exceptions"])
    for name,digest in pre["protected"].items():
        if name not in exceptions:require(sha(name)==digest,"非恢复保护输入改变 "+name)
    for name,digest in pre["source_sha256"].items():require(sha(ROOT/pre["candidate_snapshot_directory"]/name)==digest,"候选147快照变化 "+name)
    for original,item in pre["generated_candidate_sources"].items():require(sha(ROOT/item["snapshot"])==item["sha256"],"候选生成C快照变化")
    restoration=validate_restoration(pre)
    entries=[]
    for path in sorted(ROOT.rglob("*")):
        if not path.is_file() or path.suffix.lower() in BINARY_SUFFIXES:continue
        relative=path.relative_to(ROOT)
        if any(part in relative.parts for part in (NAME,"source-initial","generated","__pycache__")):continue
        name=relative.as_posix()
        compressed=name in {"plan.json","public/runs.jsonl"}
        entries.append((path,name,compressed,sha(path)))
    entries += [(ROOT/pre["candidate_snapshot_directory"]/name,"source/"+name,False,digest) for name,digest in pre["source_sha256"].items()]
    entries += [(ROOT/item["snapshot"],"generated-source/"+Path(item["snapshot"]).name,False,item["sha256"])
                for item in pre["generated_candidate_sources"].values()]
    rebuilt=ROOT/"solver-r182-restored-rebuild.exe"
    state=dict(round=182,default_performance_adopted_this_round=False,production_published=False,
        candidate_executable_sha256=pre["candidate_executable_sha256"],candidate_source_count=147,
        standard_executable_sha256=campaign.BASELINE_SHA,restored_source_count=145,
        standard_program_restored_from_trusted_baseline=True,
        restored_rebuild_executable_sha256=sha(rebuilt) if rebuilt.exists() else None,
        first_gate_pass=False,confirmation_started=False,public_processes=546,formal_500_processes=0,
        leaf_normal_elimination_default=False,small_primal_schur_default=False,
        shared_local_row_cache_in_current_production=False,readonly_structure_query_api_retained=True,
        old_observer_current_source_binding_claimed=False,
        intentional_restoration_after_terminal=True,restoration_is_not_batch_integrity_failure=True,
        restoration_proof_sha256=sha(ROOT/"restoration-proof.json"),pre_restore_precheck_sha256=sha(PRECHECK),
        original_scoring_inputs_unchanged=True,post_terminal_source_exceptions=pre["intentional_post_terminal_exceptions"],
        meaning="closeout.standard_executable记录测评时5b候选；此状态记录事后真实恢复到R181/C80。147候选与所有546原始费用保留，未采用数值缓存。")
    manifests=dict(round=182,candidate_source_count=147,candidate_source_sha256=pre["source_sha256"],
        candidate_snapshot_directory="source/",original_frozen_snapshot_directory="source-initial/",restored_production_source_count=145,
        restored_production_source_sha256=pre["restoration_expected_source_sha256"])
    checks=dict(round=182,prepared_before_restore=True,precheck_sha256=sha(PRECHECK),
        scored_files_sha256=pre["scored_and_terminal_files"],original_protected_inputs_checked=True,
        intentional_post_terminal_exceptions=pre["intentional_post_terminal_exceptions"],
        first_batch_replayed_before_restore=True,public_processes=546,new_solver_processes=0,formal_500_processes=0,
        dual_default_histories_matched_before_restore=True)
    for name,value in (("production-state.json",state),("source-manifest.json",manifests),("archive-checks.json",checks)):
        content=data(value);entries.append((content,name,False,sha256(content).hexdigest()))
    targets=[name+(".gz" if compressed else "") for _,name,compressed,_ in entries]
    require(len(targets)==len(set(targets)),"归档条目重名")
    return entries

def verify(output):
    manifest=read(output/"manifest.json")
    require({p.relative_to(output).as_posix() for p in output.rglob("*") if p.is_file()}=={*manifest,"manifest.json"},"归档实件清单不符")
    for name,digest in manifest.items():
        path=output/name
        require(path.resolve().is_relative_to(output.resolve()) and sha(path)==digest and path.suffix.lower() not in BINARY_SUFFIXES,"归档SHA或路径不符 "+name)
    objects=read(output/"evidence/archive-index.json")["objects"]
    require(len({item["logical"] for item in objects})==len(objects) and
            len({item["stored"] for item in objects})==len(objects) and
            {item["stored"] for item in objects}==set(manifest)-{"evidence/archive-index.json"},"归档逻辑索引覆盖或唯一性不符")
    for item in objects:
        path=output/item["stored"]
        require((logical_sha(path) if item["gzip"] else sha(path))==item["logical_sha256"],"对象逻辑SHA不符")
    pre=read(output/"evidence/archive-precheck.json")
    require(pre["round"]==182 and len(pre["source_sha256"])==147 and
            len(pre["restoration_expected_source_sha256"])==145 and len(pre["protected"])==1573,
            "候选147/恢复145/原1573冻结清单不符")
    for name,digest in pre["source_sha256"].items():require(sha(output/"evidence/source"/name)==digest,"候选源码快照不符")
    for folder,plan_name,_,_,_ in BATCHES:
        summary=read(output/"evidence"/folder/"summary.json")
        require(logical_sha(output/"evidence"/(plan_name+".gz"))==summary["plan_sha256"]
                and logical_sha(output/"evidence"/folder/"runs.jsonl.gz")==summary["raw_sha256"],"批次计划/原件逻辑SHA不符")
        require(summary["processes"]==546 and summary["adoption_gate_pass"] is False and not summary["issues"] and
                summary["default_history_exact_pairs"]==summary["r180_default_history_exact_pairs"]=={"baseline":182,"candidate":182},
                "原首546及双历史轨迹结论改变")
    state=read(output/"evidence/production-state.json")
    restoration=read(output/"evidence/restoration-proof.json")
    require(state["intentional_restoration_after_terminal"] is True and state["shared_local_row_cache_in_current_production"] is False and
            restoration["source_sha256"]==pre["restoration_expected_source_sha256"] and
            restoration["standard_executable_sha256"]==state["standard_executable_sha256"]==pre["baseline_executable_sha256"] and
            restoration["ctest"]["passed"]==restoration["ctest"]["total"]==24,"生产恢复旁录缺失或不符")
    return len(manifest)


def archive(output, entries):
    require(not output.exists(), "归档目标已经存在")
    with TemporaryDirectory(prefix=".leaf-production-", dir=output.parent) as temporary:
        require(Path(temporary).resolve().is_relative_to(output.parent.resolve()), "临时目录超出目标父目录")
        package = Path(temporary)/NAME
        evidence = package/"evidence"
        manifest, objects = {}, []
        for source, name, compressed, expected in entries:
            stored = name+(".gz" if compressed else "")
            target = evidence/stored
            require(target.resolve().is_relative_to(evidence.resolve()), "复制目标超出归档")
            target.parent.mkdir(parents=True, exist_ok=True)
            if isinstance(source, bytes):
                target.write_bytes(source)
            else:
                with source.open("rb") as original, target.open("xb") as copied:
                    if compressed:
                        with gzip.GzipFile(filename="", mode="wb", fileobj=copied, mtime=0) as bundle:
                            copyfileobj(original, bundle)
                    else:
                        copyfileobj(original, copied)
                require(sha(source) == expected, "复制期间源实件变化 " + str(source))
            require((logical_sha(target) if compressed else sha(target)) == expected, "复制或压缩后逻辑SHA不符")
            relative = target.relative_to(package).as_posix()
            manifest[relative] = sha(target)
            objects.append(dict(logical=name, stored=relative, gzip=compressed, logical_sha256=expected))
        index = evidence/"archive-index.json"
        index.write_bytes(data(dict(schema=1, objects=objects, index_excludes_itself=True,
            gzip_mtime=0, executable_packaged=False, primary_score_inputs_unchanged=True)))
        manifest[index.relative_to(package).as_posix()] = sha(index)
        (package/"manifest.json").write_bytes(data(manifest))
        verify(package)
        require(not output.exists(), "打包期间目标已经产生")
        package.rename(output)
    return verify(output)


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    group=parser.add_mutually_exclusive_group()
    group.add_argument("--prepare",action="store_true")
    group.add_argument("--check",action="store_true")
    group.add_argument("--output",type=Path)
    group.add_argument("--verify",type=Path)
    args=parser.parse_args()
    if args.prepare:prepare();return
    if args.verify is not None:print(f"归档完整性与逻辑SHA通过：{verify(args.verify.resolve(strict=True))}项");return
    if args.output is not None:
        output=args.output.resolve()
        require(output.name==NAME and output.parent in (ROOT,(REPO/"knowledge/experiments/data").resolve(strict=True)),"只能新建本轮具名归档")
        require(not output.exists(),"目标已存在，不允许覆盖")
    entries=collect()
    if args.output is None:print(f"恢复及原证据核对通过，{len(entries)}项；未生成归档或运行求解")
    else:print(f"已归档并复核{archive(output,entries)}项：{output}")

if __name__=="__main__":main()
