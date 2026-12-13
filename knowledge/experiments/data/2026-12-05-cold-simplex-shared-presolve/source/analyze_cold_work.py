"""从独立复算已通过的第 270 轮原始记录汇总冷单纯形工作量。"""

import argparse
from collections import Counter
from hashlib import file_digest
import json
import math
from pathlib import Path

ARMS = ("presolve_on", "presolve_off")
WARM_TIMES = ("total_seconds", "pricing_seconds", "dual_pricing_seconds",
              "rebuild_seconds", "dual_check_seconds", "verification_seconds")
NATIVE_TIMES = ("init", "factor", "solve_n", "solve_t", "ftran", "btran", "update", "dual_row_solve")
WORK = ("steps_completed", "dual_steps_completed", "dual_zero_steps", "pivots", "bound_flips",
        "dual_pricing_passes", "rebuild_completed", "refactors", "work_items")


def sgm10(values):
    return 10 * math.expm1(math.fsum(math.log1p(x / 10) for x in values) / len(values)) if values else None


def factor_or_rebuild_failure(rows):
    stages = Counter()
    for row, stats in rows:
        if row["quality_pass"] or stats["stage"] not in ("update", "rebuild"):
            continue
        marker = row["cold_route"]
        phase = marker["phase"]
        objective = ("restored" if phase["objective_restored"] else
                     "feasibility" if phase["feasibility_started"] else "original")
        if stats["stage"] == "update":
            rc = stats["update"]["rc"]
            # 转回原始路径后，最后一次对偶步长仍可能保留在统计里。
            pending = stats["steps_started"] - stats["steps_completed"]
            dual_pending = stats["dual_steps_started"] - stats["dual_steps_completed"]
            if pending != 1 or dual_pending not in (0, 1):
                raise ValueError("换基更新失败没有唯一的未完成步")
            method = "dual" if dual_pending else "primal"
            step_size = stats["last_dual_theta"] if dual_pending else stats["last_theta"]
            step = method + ("_zero" if step_size == 0 else "_nonzero")
            key = f"update/{marker['warm_status']}/{rc}/{objective}/{step}"
        else:
            checks = stats["last_checks"] or {}
            ratio = checks.get("equation_ratio")
            equation = "outside" if ratio is not None and ratio > 1 else "within_or_unavailable"
            dual = "feasible" if checks.get("basis_dual_feasible") else "unqualified"
            key = f"rebuild/{marker['warm_status']}/{objective}/{equation}/{dual}"
        stages[key] += 1
    return dict(sorted(stages.items()))


def summarize(group):
    with_cold = [(row, row["cold_route"]["stats"]) for row in group
                 if row["valid_process"] and isinstance((row["cold_route"] or {}).get("stats"), dict)]
    ok = [row for row in group if row["quality_pass"]]
    small = [(row, stats) for row, stats in with_cold if row["quality_pass"] and stats["steps_completed"] <= 64]
    thresholds = sorted({row["model_index"] for row, _ in small})
    reached = {model for model in thresholds if sum(row["model_index"] == model for row, _ in small) == 2}
    warm_times = {key: math.fsum(stats[key] for _, stats in with_cold) for key in WARM_TIMES}
    update_failures = [stats for row, stats in with_cold if not row["quality_pass"] and stats["stage"] == "update"]
    # 锁版 BASICLU 初始化的绝对主元阈值。此处只对已记录的 FTRAN 主元做离线对比。
    small_pivots = [abs(stats["last_pivot"]) for stats in update_failures
                    if stats["last_pivot"] is not None and abs(stats["last_pivot"]) < 1e-14]
    presolve_times = [row["presolve_marker"]["timings"] for row in group
                      if row["valid_process"] and isinstance((row["presolve_marker"] or {}).get("timings"), dict)]
    return {
        "runs": len(group), "quality_pass": len(ok), "telemetry": len(with_cold),
        "invalid_process": sum(not row["valid_process"] for row in group),
        "pass_without_cold": sum((row["cold_route"] or {}).get("route") == "empty" for row in ok),
        "pass_with_at_most_64_paid_steps": len(small),
        "models_both_pass_with_at_most_64_paid_steps": len(reached),
        "pass_after_64_paid_steps": sum(row["quality_pass"] and stats["steps_completed"] > 64
                                        for row, stats in with_cold),
        "terminal_failure_stages": dict(Counter(stats["stage"] for row, stats in with_cold
                                                if not row["quality_pass"])),
        "terminal_native_and_report_status": dict(Counter(
            (row["cold_route"] or {}).get("warm_status", "absent") or "no_cold_status"
            for row in group if not row["quality_pass"])),
        "update_and_rebuild_failure_breakdown": factor_or_rebuild_failure(with_cold),
        "rejected_update_ftran_pivots": {
            "recorded": sum(stats["last_pivot"] is not None for stats in update_failures),
            "lt_basiclu_initial_abs_threshold": len(small_pivots),
            "min_abs_below_threshold": min(small_pivots, default=None),
            "max_abs_below_threshold": max(small_pivots, default=None),
        },
        "locally_accepted_but_failed_original": sum(
            bool((row["cold_route"] or {}).get("local_accepted")) and not row["quality_pass"] for row in group),
        "paid_work": {key: sum(stats[key] for _, stats in with_cold) for key in WORK},
        "warm_times_seconds": warm_times,
        "basis_native_times_seconds": {key: math.fsum(stats[key]["seconds"] for _, stats in with_cold)
                                       for key in NATIVE_TIMES},
        "shared_control_component_seconds": {
            key: math.fsum(timing[key] for timing in presolve_times)
            for key in ("preparation", "presolve", "recovery", "verification")},
        "scored_wall_sgm10_seconds": sgm10([row["quality_penalized_wall_seconds"] for row in group]),
        "scored_numeric_sgm10_seconds": sgm10([row["quality_penalized_numerical_seconds"] for row in group]),
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("raw", type=Path)
    parser.add_argument("replay", type=Path)
    parser.add_argument("output", type=Path)
    args = parser.parse_args()
    replay = json.loads(args.replay.read_text(encoding="utf-8"))
    with args.raw.open("rb") as stream:
        digest = file_digest(stream, "sha256").hexdigest()
    if replay.get("round") != 270 or not replay.get("fully_identical") or replay.get("raw_sha256") != digest:
        raise ValueError("原始记录缺少第 270 轮独立复算凭据")
    with args.raw.open(encoding="utf-8") as stream:
        runs = [json.loads(line) for line in stream]
    keys = {(row["arm"], row["model_index"], row["repetition"]) for row in runs}
    if len(runs) != 364 or keys != {(arm, i, j) for arm in ARMS for i in range(91) for j in range(2)}:
        raise ValueError("基准记录的双臂、模型或重复不完整")
    groups = {arm: [row for row in runs if row["arm"] == arm] for arm in ARMS}
    paired = {arm: {(row["model_index"], row["repetition"]): row for row in rows}
              for arm, rows in groups.items()}
    both = [key for key in paired[ARMS[0]] if all(paired[arm][key]["quality_pass"] for arm in ARMS)]
    result = {
        "round": 270, "verified_raw_sha256": digest, "processes": len(runs),
        "scope": "工作量计时限于有有效原生诊断的调用，所有运行保留在达标和计分中。",
        "timing_note": "重建包括法向回代、转置回代、完整对偶检查等子项，不能重复相加。"
                       "空约化通过与 64 步内冷内核通过分别统计，后者不等同于曾运行 64 步限额。",
        "arms": {arm: summarize(rows) for arm, rows in groups.items()},
        "both_pass_pairs": len(both),
        "both_pass_pair_scored_wall_sgm10_seconds": {
            arm: sgm10([paired[arm][key]["quality_penalized_wall_seconds"] for key in both]) for arm in ARMS},
    }
    with args.output.open("x", encoding="utf-8", newline="\n") as stream:
        json.dump(result, stream, ensure_ascii=False, indent=2, allow_nan=False)
        stream.write("\n")


if __name__ == "__main__":
    main()
