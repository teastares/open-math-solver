"""复核同轨迹记录并汇总实际试件和按模型的反事实费用。"""

import argparse
import copy
import math
from pathlib import Path
import statistics

import observe_fp32 as shadow


protocol = shadow.protocol


def analyze(path):
    evidence = path / "evidence"
    summary = protocol.read(evidence / "shadow/summary.json")
    raw = evidence / "shadow/runs.jsonl"
    if protocol.benchmark.sha256(raw) != summary["raw_sha256"]:
        raise ValueError("影子原始记录散列不符")
    parent = Path(r"E:\Documents\codes\solver\knowledge\experiments\data\2026-11-15-production-profile\evidence\profile\runs.jsonl")
    if protocol.benchmark.sha256(parent) != "362c95d14f64dfbf7073d5b719953f8fba93f81041f8e14a75ffa88b27e8dfd2":
        raise ValueError("第130轮基线原始数据变化")

    def rows(source):
        with source.open(encoding="utf-8") as stream:
            return [protocol.benchmark.strict_json(line) for line in stream]

    off = {row["model_index"]: row for row in rows(parent) if not row["profile_enabled"]}
    reports = rows(raw)
    if len(reports) != len(off) or len(off) != 91:
        raise ValueError("91个配对未完整记录")
    all_costs, best_costs = [], []
    seen = set()
    net_positive = 0
    for row in reports:
        index = row["model_index"]
        base = off[index]
        if (index in seen or not row["valid_process"] or not row["quality_pass"] or row["shadow_error"] is not None or
                row["input"] != base["input"] or row["model_sha256"] != base["model_sha256"] or
                row["command"][1:] != base["command"][1:] or shadow.marker(row) != row["shadow"]):
            raise ValueError(f"同点公开报告的配置或来源不符：{index}")
        seen.add(index)
        a, b = copy.deepcopy(row["report"]), copy.deepcopy(base["report"])
        a.pop("timings")
        b.pop("timings")
        if not protocol.typed_equal(a, b):
            raise ValueError(f"影子或基线报告轨迹变化：{index}")
        for key in ("energy_marker", "coupled_marker"):
            if not protocol.typed_equal(row[key], base[key]):
                raise ValueError(f"影子改变了实际FP64工作账本：{index}/{key}")
        paid = sum(note["setup_ns"] + note["destruction_ns"] + note["candidate_ns"] for note in row["shadow"])
        saved = sum(note["base_accepted_ns"] for note in row["shadow"])
        gap = (paid - saved) / 1e9
        wall = base["quality_penalized_wall_seconds"]
        if wall + gap <= 0:
            raise ValueError("跨轮反事实模型时间非正")
        all_costs.append(wall + gap)
        best_costs.append(wall + min(0, gap))
        net_positive += gap < 0

    micro = evidence / "micro-runs.jsonl"
    micro_record = protocol.read(evidence / "micro-record.json")
    if protocol.benchmark.sha256(micro) != micro_record["raw_sha256"] or micro_record["returncode"] != 0:
        raise ValueError("微测运行或原始记录不符")
    first, *pairs, last = rows(micro)
    if (len(pairs) != 54 or first["record"] != "design" or last != dict(record="summary", pairs=54, expected_pairs=54) or
            not all(row["mixed_accepted"] and row["reference"]["accepted"] and row["expected_observed"] for row in pairs)):
        raise ValueError("微测质量或失败对照不符")
    cells = {}
    for row in pairs:
        key = row["family"] + "/" + str(row["m"])
        cell = cells.setdefault(key, [])
        if row["repeat"] != len(cell) or row["reference_first"] != (row["repeat"] % 2 == 0):
            raise ValueError("合成配对顺序不符")
        cell.append(row)
    scored = {}
    for key, cell in cells.items():
        logs = [math.log(row["mixed_seconds"] / row["reference_seconds"]) for row in cell]
        scored[key] = dict(pairs=len(cell), time_ratio=math.exp(statistics.mean(logs)),
                           fallback_pairs=sum(row["fallback"]["accepted"] for row in cell),
                           single_status=cell[0]["single"]["status"], single_minor=cell[0]["single"]["factor_minor"],
                           single_factor_return=cell[0]["single"]["factor_return"])
    score = protocol.compare_lp.shifted_geometric_mean
    return dict(equal_public_non_timing_pairs=len(seen), equal_energy_and_coupled_ledgers=len(seen),
                models_with_positive_shadow_savings=net_positive,
                previous_off_sgm10=score([row["quality_penalized_wall_seconds"] for row in off.values()]),
                hypothetical_always_probe_sgm10=score(all_costs), hypothetical_retrospective_probe_sgm10=score(best_costs),
                estimate_scope="按第130轮同轨迹墙钟增减本轮Schur费用。后验按模型选择无路由成本，未验证HSD整组。",
                shadow_raw_sha256=summary["raw_sha256"], micro_raw_sha256=micro_record["raw_sha256"], micro_pairs=len(pairs),
                micro_cells=scored, additional_lp_runs=0)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("root", type=Path)
    parser.add_argument("output", type=Path)
    args = parser.parse_args()
    result = analyze(args.root)
    protocol.save(args.output, result)
    print(protocol.json.dumps(result, ensure_ascii=False))
