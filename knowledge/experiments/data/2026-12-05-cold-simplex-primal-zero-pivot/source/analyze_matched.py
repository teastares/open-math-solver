"""复算第 271 轮合法替代、失败终点和同模型达标配对。"""

import argparse
from collections import Counter
from hashlib import file_digest
import json
import math
from pathlib import Path


def shifted_time(values):
    if not values:
        return None
    return 10 * math.expm1(math.fsum(math.log1p(value / 10) for value in values) / len(values))


def short_success(rows):
    return sum(row["quality_pass"] and type(row["simplex_iterations"]) is int
               and row["simplex_iterations"] <= 64 for row in rows)


def analyze(before, after, wall_times):
    if len(before) != 182 or len(after) != 182:
        raise ValueError("每组必须包含 182 次运行")
    matched = {(row["model_index"], row["repetition"]): row for row in after}
    outcome = Counter()
    failed_at_risk = Counter()
    selected = Counter()
    common_pass_before, common_pass_after = [], []
    for old in before:
        key = old["model_index"], old["repetition"]
        new = matched.pop(key)
        if old["input"] != new["input"]:
            raise ValueError("配对输入不一致")
        result = ("pass" if old["quality_pass"] else "fail") + "/" + ("pass" if new["quality_pass"] else "fail")
        outcome[result] += 1
        before_tie, after_tie = old["tie"] or {}, new["tie"] or {}
        if after_tie.get("applied", 0):
            selected[result] += 1
        if result == "pass/pass":
            common_pass_before.append(wall_times[old["run_index"]])
            common_pass_after.append(wall_times[new["run_index"]])
        if before_tie.get("singular_at_risk", 0):
            failed_at_risk["observe_terminal_singular"] += 1
            if before_tie.get("singular_with_alternative", 0):
                failed_at_risk["observe_terminal_singular_with_alternative"] += 1
                failed_at_risk["alternate_pair_apply_pass"] += new["quality_pass"]
                failed_at_risk["alternate_pair_apply_singular"] += (new["warm"]["update"] or {}).get("rc") == -6
    return {
        "pair_outcomes": dict(outcome), "apply_selected_pair_outcomes": dict(selected),
        "observe_singular_pair_outcomes": dict(failed_at_risk),
        "pass_at_most_64_actual_steps": {"observe": short_success(before), "apply": short_success(after)},
        "common_pass_wall_sgm10_seconds": {
            "observe": shifted_time(common_pass_before), "apply": shifted_time(common_pass_after)},
        "common_pass_pairs": len(common_pass_before),
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ("summary", "raw", "replay", "output"):
        parser.add_argument(name, type=Path)
    args = parser.parse_args()
    proof = json.loads(args.replay.read_text(encoding="utf-8"))
    if proof.get("round") != 271 or proof.get("fully_identical") is not True:
        raise ValueError("缺少第 271 轮独立复算凭据")
    for path, key in ((args.summary, "summary_sha256"), (args.raw, "raw_sha256")):
        with path.open("rb") as stream:
            if file_digest(stream, "sha256").hexdigest() != proof[key]:
                raise ValueError(f"复算原件散列变动：{path}")
    summary = json.loads(args.summary.read_text(encoding="utf-8"))
    time = {}
    rebuild = {}
    with args.raw.open(encoding="utf-8") as stream:
        for row in map(json.loads, stream):
            time[row["run_index"]] = row["elapsed_wall_seconds"]
            native = (row["cold_route"] or {}).get("stats") or {}
            if row["quality_pass"] or native.get("stage") != "rebuild":
                continue
            checks = native.get("last_checks") or {}
            ratio = checks.get("equation_ratio")
            equation = "missing" if ratio is None else "outside" if ratio > 1 else "within"
            basis = checks.get("basis_dual_feasible")
            dual = "missing" if basis is None else "feasible" if basis else "unqualified"
            rebuild.setdefault(row["arm"], Counter())[equation + "/" + dual] += 1
    if sorted(time) != list(range(728)) or summary["processes"] != 728:
        raise ValueError("原始对照运行不完整")
    result = {"round": 271, "summary_sha256": proof["summary_sha256"], "raw_sha256": proof["raw_sha256"],
              "description": "同对候选终点可以由较早换基改变；本统计仅对照观测终点与改选组结果。",
              "failed_rebuild_equation_and_basis_dual": {arm: dict(counts) for arm, counts in rebuild.items()},
              "arms": {state: analyze(summary["arms"][state + "_observe"]["rows"],
                                      summary["arms"][state + "_apply"]["rows"], time)
                       for state in ("presolve_on", "presolve_off")}}
    with args.output.open("x", encoding="utf-8", newline="\n") as stream:
        json.dump(result, stream, ensure_ascii=False, indent=2, allow_nan=False)
        stream.write("\n")


if __name__ == "__main__":
    main()
