"""用整批分母估算阶段缩短的影响；非计分，不能作为首批或反序成绩。"""
import math, json, hashlib, statistics
from pathlib import Path

here = Path(__file__).resolve().parent
sha = lambda p: hashlib.sha256(p.read_bytes()).hexdigest()
read = lambda p: json.loads(p.read_text(encoding="utf-8"))


def require(ok, why):
    if not ok:
        raise ValueError(why)


def calculate(folder):
    result = read(folder / "summary.json")
    receipt = read(folder / "replay.json")
    require(receipt["identical"] and receipt["summary_sha256"]==sha(folder/"summary.json")
            and sha(folder/"observations.jsonl.gz")==result["raw_sha256"], "独立复算凭据不一致")
    rows = result["rows"]
    require(not result["errors"] and result["quality"]==result["exact"]==result["files"]==len(rows)==182,
            "观察未全部核验")
    by_key = {(r["model_index"],r["repetition"]):r for r in rows}
    require(set(by_key)=={(i,j) for i in range(91) for j in range(2)}, "缺少固定任务")
    phases = ["primal_reduce", "primal_recover"]
    groups = {}
    for r in rows:
        for name in ("all",r["backend"]+("_search" if r["used_search"] else "_no_search")):
            groups.setdefault(name,[]).append(r)
    costs = {}
    for name, group in groups.items():
        total = {k:math.fsum(r["windows"][k] for r in group)*1e3 for k in rows[0]["windows"]}
        rest = math.fsum(r["unassigned"] for r in group)*1e3
        require(abs(math.fsum(v for k,v in total.items() if k!="whole_worker")+rest-total["whole_worker"])<1e-6, "时间分解不一致")
        costs[name]=dict(runs=len(group),milliseconds=total,unassigned_ms=rest,
                         calls={k:sum(r["calls"][k] for r in group) for k in rows[0]["calls"]})
    def window(r):
        return math.fsum(r["windows"][k] for k in phases)
    def project(basis, share):
        times = [r[basis] for r in rows]
        after = [r[basis]-share*window(r) for r in rows]
        require(min(after)>=0, "阶段超过进程时间，拒绝剪裁")
        def mean(xs):
            return 10*math.expm1(math.fsum(math.log1p(x/10) for x in xs)/len(xs))
        start, end = mean(times),mean(after)
        part = {i:math.fsum(-math.log1p(-share*window(r)/(10+r[basis]))
                            for r in (by_key[i,j] for j in range(2))) for i in range(91)}
        denom=math.fsum(part.values())
        values=[x/denom*(start-end)*1e3 for x in part.values()]
        require(abs(math.fsum(values)-(start-end)*1e3)<1e-9, "分解不一致")
        return dict(estimate_ms=end*1e3,base_ms=start*1e3,saving_ms=(start-end)*1e3,
                    top_model_fraction=max(part.values())/denom,top_five_fraction=math.fsum(sorted(part.values())[-5:])/denom,
                    per_model_ms=values)
    estimates={basis:{str(p):project(basis,p/100) for p in (20,50,100)} for basis in ("original_wall","measured_wall")}
    primary=estimates["original_wall"]["50"]
    require(abs(primary["base_ms"]-91.564)<0.00051, "与原主批不符")
    both=sum(all(by_key[i,j]["calls"][p]>0 for j in range(2) for p in phases) for i in range(91))
    return dict(round=277,scored=False,replay_sha256=sha(folder/"replay.json"),groups=costs,
                models_with_both_phases_each_repeat=both,models_above_1ms_each_repeat=sum(
                all(window(by_key[i,j])>=0.001 for j in range(2)) for i in range(91)),
                estimates=estimates,original_external_gap_ms=0.3062008393946991,
                prioritize_kernel=both>=46 and primary["saving_ms"]>0.3062008393946991,
                clock_reads=sum(r["clock"]["measurement_reads"] for r in rows),
                clock_median_ns=statistics.median(r["clock"]["median_ticks"]*1e9/r["clock"]["frequency"] for r in rows))


if __name__=="__main__":
    print(json.dumps(calculate(here),ensure_ascii=False,indent=2,allow_nan=False))
