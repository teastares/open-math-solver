"""按完整配对保留各模型权重，估算阶段加速能在端到端评分中体现多少。"""

import argparse
import math
from pathlib import Path
import statistics

import profile_production as production


protocol = production.protocol
SCENARIOS = {
    "cholmod_numeric_2x": ("cholmod_numeric",),
    "cholmod_numeric_and_solve_2x": ("cholmod_numeric", "cholmod_solve"),
    "all_factor_assembly_2x": production.PARTITIONS["numeric_and_assembly"],
    "factor_direction_and_recovery_2x": tuple(stage for group in (
        "numeric_and_assembly", "direct_and_recovery", "direction_search",
    ) for stage in production.PARTITIONS[group]),
}


def analyze(raw, summary_path, reference_path):
    summary = protocol.read(summary_path)
    if protocol.benchmark.sha256(raw) != summary["raw_sha256"]:
        raise ValueError("剖析原始记录身份不符")
    with raw.open(encoding="utf-8") as stream:
        rows = [protocol.benchmark.strict_json(line) for line in stream]
    if len(rows) != 182 or not all(row["valid_process"] and row["quality_pass"] for row in rows):
        raise ValueError("按同轨迹归因需要所有运行达标且过程可用")

    on = {row["model_index"]: row for row in rows if row["profile_enabled"]}
    off = {row["model_index"]: row for row in rows if not row["profile_enabled"]}
    expected = {pair["model_index"] for pair in summary["pairs"] if pair["equivalent_path"]}
    if set(on) != set(off) or set(on) != expected or len(on) != 91:
        raise ValueError("归因模型与已核对配对集合不一致")
    for index in on:
        if (on[index]["input"] != off[index]["input"] or
                not production.compare_pair(off[index], on[index])["equivalent_path"]):
            raise ValueError(f"报告轨迹变化：{index}")
    for row in on.values():
        if production.check_profile(row["stderr"], True) != row["profile"]:
            raise ValueError("解析后的阶段记录与 stderr 不一致")

    def score(values):
        return protocol.compare_lp.shifted_geometric_mean(values)

    results = {}
    baseline = score([row["quality_penalized_wall_seconds"] for row in off.values()])
    profile_wall = score([row["quality_penalized_wall_seconds"] for row in on.values()])
    for name, stages in SCENARIOS.items():
        costs = {index: sum(row["profile"]["stages"][stage]["exclusive_ns"] for stage in stages) / 1e9
                 for index, row in on.items()}
        projections = {}
        for label, records, arm_score in (("profiled", on, profile_wall), ("unprofiled", off, baseline)):
            walls = {index: row["quality_penalized_wall_seconds"] for index, row in records.items()}
            halves = [wall - costs[index] / 2 for index, wall in walls.items()]
            if any(value < 0 for value in halves):
                raise ValueError("估算后端到端时间为负")
            projected = score(halves)
            projections[label] = dict(wall_sgm10=projected, reduction_pct=100 * (1 - projected / arm_score))
        shares = [cost / (on[index]["profile"]["total_inclusive_ns"] / 1e9) for index, cost in costs.items()]
        results[name] = dict(stages=stages, model_median_share=statistics.median(shares),
                             aggregate_profiled_seconds=math.fsum(costs.values()), **projections)
    reference = protocol.read(reference_path)
    old_highs = reference["arms"]["highs"]["wall_sgm10"]
    return dict(models=len(on), scope="用逐模型独占阶段秒数估算同一轨迹的2倍提速，并扣除整段时间的一半",
                limits="无新求解成绩。忽略转换、额外精化及回退，假定其余时间和轨迹不变。"
                "未插桩基线应用同模型插桩成本估计；HiGHS 仅为第129轮的跨轮尺度参照。",
                unprofiled_wall_sgm10=baseline, profiled_wall_sgm10=profile_wall,
                previous_round_highs_wall_sgm10=old_highs, scenarios=results,
                profile_raw_sha256=summary["raw_sha256"],
                reference_summary_sha256=protocol.benchmark.sha256(reference_path), extra_solver_runs=0)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("raw", type=Path)
    parser.add_argument("summary", type=Path)
    parser.add_argument("reference", type=Path)
    parser.add_argument("output", type=Path)
    args = parser.parse_args()
    result = analyze(args.raw, args.summary, args.reference)
    protocol.save(args.output, result)
    print(protocol.json.dumps(result, ensure_ascii=False))
