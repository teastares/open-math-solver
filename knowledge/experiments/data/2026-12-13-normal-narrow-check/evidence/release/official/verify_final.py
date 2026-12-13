"""按原先的六阶段计划逐条核对最终对照。成绩只由预先约定的末批决定。"""
from pathlib import Path
import gzip, json, math, hashlib, statistics

HERE = Path(__file__).resolve().parent
sha = lambda data: hashlib.sha256(data).hexdigest()
read = lambda p: json.loads(p.read_bytes())
checkplan = "a13e7e5af0f1ff802be6fb0e94dc5b3d58bfec16bf98b6bed61c360726822d38"


def check(ok, msg):
    if not ok:
        raise ValueError(msg)


def audit():
    plan = read(HERE/"plan.json")
    result = read(HERE/"results/closeout.json")
    check(sha((HERE/"plan.json").read_bytes())==result["plan_sha256"]==checkplan, "计划有变化")
    check((plan["time_limit"],plan["wall_timeout"],plan["threads"])==(5,35,1), "预算不符")
    total = 0
    for stage,n in zip(("compatibility-development","compatibility-probe","development","probe","netlib","highs"),
                        (22,12,66,36,182,182),strict=True):
        f = HERE / "results" / stage
        lines = gzip.decompress((f/"runs.jsonl.gz").read_bytes())
        check(sha(lines)==result["raw_sha256"][stage]==read(f/"summary.json")["raw_sha256"], "原始记录有变化")
        rows = [json.loads(row) for row in lines.splitlines()]
        check(len(rows)==n==result["stage_counts"][stage], "阶段规模变化")
        for i,(row,job) in enumerate(zip(rows,plan["stages"][stage]["runs"],strict=True)):
            check(row["run_index"]==i and row["command"]==job["command"]
                  and row["requested_variant"]==job["variant"] and row["model_sha256"]==job["sha256"]==row["model_sha256_after"]
                  and row["solver_sha256_before"]==row["solver_sha256_after"]==plan["protected"][job["command"][0]]
                  and row["configuration_matches"] and row["valid_process"],"执行身份或运行状态不一致")
        total += n
    check(total==500 and result["official_protocol_passed"] and result["release_gate_pass"], "阶段资格未通过")
    pairs = {}
    for row in rows:
        name = row["requested_variant"]
        m = row["model_sha256"]
        check(row["report"]["options"]["threads"]==1 and row["report"]["options"]["time_limit"]==5,
              "实际资源配置不符")
        check(row["quality_pass"] and row["status"]=="optimal" and row["returncode"]==0
              and row["elapsed_wall_seconds"]==row["quality_penalized_wall_seconds"]
              and row["numerical_seconds"]==row["quality_penalized_numerical_seconds"],"末批存在非达标或计罚结果")
        check(name not in pairs.setdefault(m,{}),"任务重复")
        pairs[m][name]=row
    check(len(pairs)==91 and all(set(x)=={"diagnostic_on","highs"} for x in pairs.values()), "模型配对有变化")
    out = {}
    def sgm(vals):
        return 10*math.expm1(math.fsum(math.log1p(t/10) for t in vals)/len(vals))
    for name in ("diagnostic_on","highs"):
        items=[v[name] for v in pairs.values()]
        walls=[r["quality_penalized_wall_seconds"] for r in items]
        versions={r["report"]["backend_version"] for r in items}
        exes={r["solver_sha256_before"] for r in items}
        check(len(versions)==len(exes)==1 and abs(sgm(walls)-result["wall"][name])<1e-10,"交叉复算不一致")
        out[name]=dict(quality=len(items),version=versions.pop(),executable_sha256=exes.pop(),
                       sgm10_wall_ms=1000*sgm(walls),median_ms=1000*statistics.median(walls),
                       sgm10_numerical_ms=1000*sgm([r["quality_penalized_numerical_seconds"] for r in items]))
    check(out["diagnostic_on"]["executable_sha256"]==result["candidate_sha256"] and out["highs"]["version"]=="1.15.1",
          "末批程序不符")
    trial=[x["diagnostic_on"]["elapsed_wall_seconds"] for x in pairs.values()]
    highs=[x["highs"]["elapsed_wall_seconds"] for x in pairs.values()]
    wins=sum(a<b for a,b in zip(trial,highs))
    losses=sum(a>b for a,b in zip(trial,highs))
    loggain=[math.log1p(b/10)-math.log1p(a/10) for a,b in zip(trial,highs)]
    gap=1000*(sgm(highs)-sgm(trial))
    contributions=[dict(model_sha256=k,candidate_minus_highs_ms=1000*(a-b),gain_in_full_sgm10_ms=g*gap/math.fsum(loggain))
                   for k,a,b,g in zip(pairs,trial,highs,loggain,strict=True)]
    check(abs(sum(v["gain_in_full_sgm10_ms"] for v in contributions)-gap)<1e-8,"全体分母归因不一致")
    parity = sgm(trial)<=sgm(highs)
    check(parity==result["goal_achieved"] and result["no_per_model_quality_loss"],"原目标判定不符")
    return dict(round=278,original_goal_met=parity,six_stage_runs=total,models=len(pairs),
                plan_sha256=checkplan,closeout_sha256=sha((HERE/"results/closeout.json").read_bytes()),
                results=out,candidate_faster=wins,highs_faster=losses,ties=91-wins-losses,
                relative_percent=100*(sgm(trial)/sgm(highs)-1),gain_ms=gap,
                contributions=sorted(contributions,key=lambda r:-r["gain_in_full_sgm10_ms"]))


if __name__=="__main__":
    print(json.dumps(audit(),indent=2,allow_nan=False))
