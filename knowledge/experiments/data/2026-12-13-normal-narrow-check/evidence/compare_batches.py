"""独立重建两批原始结果，按同一程序、模型与重复号核对反序、计数和非计时输出。"""

import argparse
from copy import deepcopy
from hashlib import file_digest
from importlib.util import module_from_spec, spec_from_file_location
import json
import math
from pathlib import Path
import statistics
import sys

sys.dont_write_bytecode = True
HERE = Path(__file__).resolve().parent
REVERSE = HERE / "confirmation.py"
SUMMARY = HERE / "paired-confirmation.json"
PROOF = HERE / "paired-confirmation-proof.json"
REVERSE_SHA = "16a1d751b6fe7d416c6bdc4fdb53587abb28db8f0ce0e002a0af44b28752ec6d"
with REVERSE.open("rb") as stream:
    if file_digest(stream, "sha256").hexdigest() != REVERSE_SHA:
        raise ValueError("反序计划生成与资格核验程序已变化")
spec = spec_from_file_location("r278_reversed", REVERSE)
reverse = module_from_spec(spec)
spec.loader.exec_module(reverse)
base = reverse.base
require, sha, read, save = base.require, base.sha, base.read, base.save
SCRIPT = Path(__file__).resolve()
MODELS = range(91)
REPEATS = range(2)
PAIRS = tuple((i, j) for i in MODELS for j in REPEATS)


def verify_order(first, second, engine):
    require(first["stage"] == "full_lp_primary" and second["stage"] == "full_lp_confirmation"
            and second["reverse_confirmation"] is True and second["primary_plan_sha256"] == reverse.EXPECTED[reverse.PRIMARY]
            and second["primary_replay_sha256"] == reverse.EXPECTED[reverse.REPLAY]
            and len(first["jobs"]) == len(second["jobs"]) == 728, "批次或分母不同")
    for field in first.keys() - {"role", "stage", "protected", "jobs"}:
        require(engine.identical(first[field], second[field]), f"两批资源、程序或协议变化 {field}")
    for n, job in enumerate(first["jobs"]):
        expected = deepcopy(job)
        require(expected["entry"]["position_in_pair"] == n % 4, "首批位置不符")
        expected["entry"]["position_in_pair"] = 3 - n % 4
        require(engine.identical(expected, second["jobs"][n ^ 3]), "两批未严格逐组反序")


def batch(plan, path, plan_sha, replay, replay_sha, engine, comparator, locks):
    summary, tokens = reverse.verified_batch(plan, path, plan_sha, replay, replay_sha, locks)
    raw = replay.parent / "runs.jsonl"
    with raw.open(encoding="utf-8") as source:
        rows = [engine.p.benchmark.strict_json(line) for line in source]
    # 复用原始判定，逐条复核命令、程序、原模型、回执、精度、计罚及按题重采样的整体结果。
    prior_stage = base.STAGE
    try:
        base.STAGE = plan["stage"]
        recomputed = base.summarize(rows, plan, engine, comparator)
    finally:
        base.STAGE = prior_stage
    recomputed.update(plan_sha256=plan_sha, raw_sha256=sha(raw))
    require(engine.identical(recomputed, summary), "从原始逐题报告重建分数、工作量或资格不一致")
    keyed = {(r["arm"], r["model_index"], r["repetition"]): r for r in rows}
    require(len(keyed) == len(rows) == 728
            and set(keyed) == {(arm, *pair) for arm in base.ARMS for pair in PAIRS}, "四组任务分母不完整")
    return keyed, summary, tokens


def work(rows):
    """每项计数记录原有可用分母，缺失不补零。计数分析不改变任何题的评分。"""
    data = {}
    for arm in base.ARMS:
        counts = [base.work_counts(rows[arm, *pair]) for pair in PAIRS]
        data[arm] = {}
        for key in base.COUNTERS:
            values = [entry[key] for entry in counts if entry[key] is not None]
            data[arm][key] = dict(reported=len(values), missing=len(PAIRS)-len(values),
                                  total=sum(values) if values else None)
    return data


def batch_view(rows, summary):
    out = {}
    for other in ("stock", "baseline", "highs"):
        by_model = []
        for model in MODELS:
            def cost(arm):
                values = [rows[arm, model, j]["quality_penalized_wall_seconds"] for j in REPEATS]
                return 10 * math.expm1(math.fsum(math.log1p(v / 10) for v in values) / len(values))
            trial, control = cost("candidate"), cost(other)
            require(control > 0, "对照程序单题计罚耗时非正")
            by_model.append(100 * (trial / control - 1))
        out[other] = dict(faster_models=sum(d < 0 for d in by_model), models=len(by_model),
                          median_model_percent=statistics.median(by_model),
                          percent=summary["comparisons"]["candidate/" + other]["wall"]["percent_change"])
    return {**{key: summary[key] for key in (
        "arms", "comparisons", "matched_candidate_minus_stock", "candidate_stock_exact_pairs",
        "candidate_r276_exact_pairs", "stock_official_exact_pairs", "matched_speed_supported",
        "official_speed_supported", "non_time_gate_pass", "all_quality_pass", "eligible_for_confirmation")},
        "candidate_against": out}


def non_time_differences(a, b, engine, comparator):
    # 时钟和组内位置不同是反序的直接结果。原报告中的解、原模型验算及诊断全部保留。
    fields = ("returncode", "classification", "status", "error", "quality_pass", "quality_failure",
              "configuration_matches", "valid_process", "numerical_budget_exceeded", "wall_budget_exceeded")
    differences = ["process/" + name for name in fields if not engine.p.typed_equal(a[name], b[name])]
    if a["arm"] == "highs":
        for name in ("stderr", *(k for k in a if k.endswith(("_marker", "_marker_error")))):
            if not engine.p.typed_equal(a[name], b[name]):
                differences.append("highs/" + name)
        if not all(isinstance(r["report"], dict) and r["report"].get("backend") == "highs" for r in (a, b)):
            differences.append("highs/report_unavailable")
        else:
            left, right = ({k: v for k, v in r["report"].items() if k != "timings"} for r in (a, b))
            differences.extend(comparator.differences(left, right, "highs/stdout"))
            if set(a["report"].get("timings") or {}) != set(b["report"].get("timings") or {}):
                differences.append("highs/timing_fields")
    else:
        differences.extend(base.previous.trace_differences(a, b, engine, comparator))
    return [item for i, item in enumerate(differences) if item not in differences[:i]]


def across_batches(first, second, engine, comparator):
    exact = dict.fromkeys(base.ARMS, 0)
    same_work = dict.fromkeys(base.ARMS, 0)
    changes, work_changes = [], []
    for key, row in first.items():
        other = second[key]
        arm, model, repeat = key
        require(other["run_index"] == (row["run_index"] ^ 3)
                and row["position_in_pair"] + other["position_in_pair"] == 3
                and all(engine.p.typed_equal(row[k], other[k]) for k in (
                    "arm", "input", "command", "model_index", "repetition", "model_sha256",
                    "solver_sha256_before", "solver_sha256_after", "actual_child_environment")),
                "两批程序、模型、参数、环境或反序位置不一致")
        pair = dict(arm=arm, model_index=model, repetition=repeat, primary_index=row["run_index"],
                    confirmation_index=other["run_index"], input=row["input"])
        diff = non_time_differences(row, other, engine, comparator)
        if diff:
            changes.append({**pair, "fields": diff})
        else:
            exact[arm] += 1
        left, right = base.work_counts(row), base.work_counts(other)
        delta = {k: dict(primary=left[k], confirmation=right[k]) for k in base.COUNTERS if left[k] != right[k]}
        if delta:
            work_changes.append({**pair, "counts": delta})
        else:
            same_work[arm] += 1
    require(sum(exact.values()) + len(changes) == sum(same_work.values()) + len(work_changes) == 728,
            "程序非计时或工作量对照未覆盖全体")
    return dict(exact_non_timing_pairs=exact, cross_batch_exact=not changes, differences=changes,
                exact_work_pairs=same_work, work_differences=work_changes)


def compare(plan_sha, replay_sha):
    script_sha = sha(SCRIPT)
    reverse_replay = reverse.RESULTS / "replay-proof.json"
    require(sha(reverse.PLAN) == plan_sha and sha(reverse_replay) == replay_sha, "反序计划或独立核验凭据变化")
    plan, engine, comparator = reverse.make_plan()
    require(engine.identical(plan, read(reverse.PLAN)), "反序任务不能由首批和构建原件复建")
    primary = read(reverse.PRIMARY)
    verify_order(primary, plan, engine)
    locks = {}
    with engine.share().hold_readonly([reverse.PRIMARY, reverse.PLAN, reverse.REPLAY, reverse_replay,
                                      reverse.REPLAY.parent / "runs.jsonl", reverse.RESULTS / "runs.jsonl"]):
        a, first, x = batch(primary, reverse.PRIMARY, reverse.EXPECTED[reverse.PRIMARY], reverse.REPLAY,
                            reverse.EXPECTED[reverse.REPLAY], engine, comparator, locks)
        b, second, y = batch(plan, reverse.PLAN, plan_sha, reverse_replay, replay_sha, engine, comparator, locks)
        require(len(set(x + y)) == 6 and first["raw_sha256"] == plan["primary_raw_sha256"]
                and first["raw_sha256"] != second["raw_sha256"], "两批采集、分析、核验必须全部独立")
        checks = across_batches(a, b, engine, comparator)
        first_passed, second_passed = reverse.gates(first), reverse.gates(second)
        common = dict(round=278, primary_plan_sha256=first["plan_sha256"], confirmation_plan_sha256=plan_sha,
                      primary_raw_sha256=first["raw_sha256"], confirmation_raw_sha256=second["raw_sha256"],
                      primary_replay_sha256=reverse.EXPECTED[reverse.REPLAY], confirmation_replay_sha256=replay_sha,
                      comparison_script_sha256=script_sha, confirmation_script_sha256=REVERSE_SHA,
                      primary_passed=first_passed, confirmation_passed=second_passed,
                      both_batches_passed=first_passed and second_passed,
                      exact_non_timing_pairs=checks["exact_non_timing_pairs"],
                      cross_batch_exact=checks["cross_batch_exact"])
        result = {**common, **checks, "reversed_jobs": len(a), "primary_work": work(a),
                  "confirmation_work": work(b), "primary": batch_view(a, first),
                  "confirmation": batch_view(b, second),
                  "interpretation": "两批分别按冻结门槛判定。跨批只核对非计时结果和工作量，未合并计时。"
                                    "工作量一致包含计数可用性一致，各计数的实际报告分母另列。"}
        for path, digest in locks.items():
            require(sha(path) == digest, f"批次复算期间原件变化 {path}")
        engine.p.check_protected(plan)
        require(sha(SCRIPT) == script_sha, "复算程序发生变化")
    return result, common, engine, x+y


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("action", choices=("analyze", "verify"))
    parser.add_argument("--sha", required=True, help="反序计划 SHA256")
    parser.add_argument("--replay-sha", required=True, help="反序独立复算凭据 SHA256")
    args = parser.parse_args()
    result, common, engine, tokens = compare(args.sha.lower(), args.replay_sha.lower())
    require(base.TOKEN not in tokens, "本次复算与单批进程复用")
    if args.action == "analyze":
        save(SUMMARY, {**result, "analysis_token": base.TOKEN})
    else:
        with engine.share().hold_readonly([SUMMARY]):
            stored = read(SUMMARY)
            analysis_token = stored.pop("analysis_token")
            require(isinstance(analysis_token, str) and len(analysis_token) == 32
                    and analysis_token not in (*tokens, base.TOKEN)
                    and engine.identical(stored, result), "两批配对重算结果不一致或非独立进程")
            save(PROOF, {**common, "fully_identical": True, "paired_confirmation_sha256": sha(SUMMARY),
                         "analysis_token": analysis_token, "process_token": base.TOKEN})
    print(json.dumps({**common, "action": args.action, "paired_confirmation_sha256": sha(SUMMARY)},
                     ensure_ascii=False), flush=True)


if __name__ == "__main__":
    main()
