"""第 278 轮独立反序复验。每个模型、重复的四个程序逆序，保留其他全部条件。"""

import argparse
from copy import deepcopy
from hashlib import file_digest
from importlib.util import module_from_spec, spec_from_file_location
from pathlib import Path
import sys

sys.dont_write_bytecode = True
HERE = Path(__file__).resolve().parent
PRIMARY = HERE / "fresh-use.json"
REPLAY = HERE / "fresh-use-run/replay-proof.json"
RUNNER = HERE / "performance.py"
PLAN = HERE / "confirmation.json"
RESULTS = HERE / "confirmation-run"
STAGE = "full_lp_confirmation"
EXPECTED = {
    RUNNER: "e9ce3ece8b961faedecc38d58efe9f89b42bf03713e1e8f4ae979d49f8da0be6",
    PRIMARY: "a0ebcfed7f0e6817cea6c1b07276e2738bd5b686a5ecdb754b9ecf427b73a831",
    REPLAY: "1d07959aa3e62bd85a6eb24562197b49ceb3e9df8af1a3cdc0f6084da5ec6a5e",
}
with RUNNER.open("rb") as stream:
    if file_digest(stream, "sha256").hexdigest() != EXPECTED[RUNNER]:
        raise ValueError("首批固定计时、验证和评分实现变化")
spec = spec_from_file_location("r278_primary", RUNNER)
base = module_from_spec(spec)
spec.loader.exec_module(base)
require, read, protect, sha = base.require, base.read, base.protect, base.sha


def gates(summary):
    """直接从各批结果检查资格，禁止用两批拼接值改变任一批结论。"""
    stock = summary["comparisons"]["candidate/stock"]["wall"]
    official = summary["comparisons"]["candidate/baseline"]["wall"]
    quality = all(summary["arms"][arm]["quality"] == summary["arms"][arm]["valid"] ==
                  summary["arms"][arm]["runs"] == 182 for arm in base.ARMS)
    traces = summary["stock_official_exact_pairs"] == summary["candidate_r276_exact_pairs"] == 182
    rebuilt_speed = stock["percent_change"] < 0 and stock["ratio_ci95"][1] <= 1
    official_speed = official["ratio_ci95"][1] <= 1
    eligible = quality and traces and rebuilt_speed and official_speed
    require(summary["compiler_profile_mode"] == "fresh-use"
            and summary["all_quality_pass"] is quality and summary["non_time_gate_pass"] is traces
            and summary["matched_speed_supported"] is rebuilt_speed
            and summary["official_speed_supported"] is official_speed
            and summary["eligible_for_confirmation"] is eligible, "质量、两项非计时要求或两项速度判定无法复算")
    return eligible


def verified_batch(plan, path, plan_sha, replay, replay_sha, locks):
    protect(locks, path, plan_sha)
    proof = read(protect(locks, replay, replay_sha))
    require(proof["fully_identical"] is True and proof["round"] == plan["round"] == 278
            and proof["plan_sha256"] == plan_sha
            and proof["trace_reference_raw_sha256"] == plan["trace_reference_raw_sha256"]
            and proof["trace_reference_replay_sha256"] == plan["trace_reference_replay_sha256"],
            "复算凭据与计划或第 276 轮参照不同")
    for name, key in (("runs.jsonl", "raw"), ("summary.json", "summary"), ("run-proof.json", "run_proof"),
                      ("analysis-proof.json", "analysis_proof"), ("report.md", "report")):
        protect(locks, replay.parent / name, proof[key + "_sha256"])
    run, analysis, summary = (read(replay.parent / name) for name in
                              ("run-proof.json", "analysis-proof.json", "summary.json"))
    require(run["stage"] == summary["stage"] == plan["stage"] and summary["role"] == plan["role"]
            and run["processes"] == summary["processes"] == len(plan["jobs"]) == 728
            and run["compiler_profile_mode"] == plan["compiler_profile_mode"]
            and run["image_sha256"] == {arm: plan[arm + "_sha256"] for arm in base.ARMS}
            and run["raw_path"] == str(replay.parent / "runs.jsonl")
            and run["process_token"] == analysis["run_token"] == proof["run_token"]
            and len({row["process_token"] for row in (run, analysis, proof)}) == 3
            and all(row["round"] == 278 and row["plan_sha256"] == plan_sha
                    and row["raw_sha256"] == proof["raw_sha256"] for row in (run, analysis, summary))
            and all(analysis[key] == proof[key] for key in
                    ("summary_sha256", "run_proof_sha256", "trace_reference_raw_sha256", "trace_reference_replay_sha256")),
            "采集、原始记录、分析及复算凭据不一致")
    gates(summary)
    return summary, (run["process_token"], analysis["process_token"], proof["process_token"])


def make_plan():
    for item, expected in EXPECTED.items():
        require(sha(item) == expected, f"首批绑定原件变化 {item}")
    original = read(PRIMARY)
    plan, engine, comparator = base.make_plan("fresh-use", original["matched_build_sha256"])
    require(engine.identical(original, plan) and original["stage"] == "full_lp_primary", "首批计划不能完整重建")
    locks = plan["protected"]
    protect(locks, Path(__file__).resolve())
    first, _ = verified_batch(original, PRIMARY, EXPECTED[PRIMARY], REPLAY, EXPECTED[REPLAY], locks)
    require(gates(first), "首批未达到反序条件")
    plan.update(stage=STAGE, reverse_confirmation=True, primary_plan_sha256=EXPECTED[PRIMARY],
                primary_raw_sha256=first["raw_sha256"], primary_replay_sha256=EXPECTED[REPLAY],
                role="r278_fixed_public_confirmation")
    jobs = plan["jobs"]
    for start in range(0, len(jobs), 4):
        group = original["jobs"][start:start+4]
        require({j["arm"] for j in group} == set(base.ARMS)
                and len({(j["entry"]["model_index"], j["entry"]["repetition"]) for j in group}) == 1,
                "原组缺少某一程序或模型重复不一致")
        jobs[start:start+4] = reversed(jobs[start:start+4])
        for position in range(4):
            job = jobs[start+position]
            prior = deepcopy(group[3-position])
            require(prior["entry"]["position_in_pair"] == 3-position, "首批组内位置不完整")
            job["entry"]["position_in_pair"] = prior["entry"]["position_in_pair"] = position
            require(engine.identical(job, prior), "反序时改变了组内位置之外的条件")
            engine.p.check_command(job["entry"])
    engine.p.check_protected(plan)
    return plan, engine, comparator


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("action", choices=("freeze", "check", "run", "analyze", "verify"))
    parser.add_argument("--sha")
    args = parser.parse_args()
    plan, engine, comparator = make_plan()
    base.STAGE = STAGE
    if args.action == "freeze":
        base.save(PLAN, plan)
        print(sha(PLAN), flush=True)
        return
    require(args.sha and sha(PLAN) == args.sha.lower() and engine.identical(plan, read(PLAN)), "反序计划不能重建")
    if args.action == "check":
        print("已核对 728 个组内严格反序任务。")
    elif args.action == "run":
        base.capture(plan, engine, PLAN, RESULTS)
    else:
        base.analyze(args.action, plan, engine, comparator, PLAN, RESULTS)


if __name__ == "__main__":
    main()
