"""从封存的第 265、262 轮重算单线程差距及阶段费用，不运行求解器。"""
import argparse
from collections import Counter
import gzip
import hashlib
import json
import math
from pathlib import Path
import random
import statistics

ROOT = Path(__file__).resolve().parents[5]
DATA = "knowledge/experiments/data/"
PUBLIC = DATA + "2026-12-05-dsyrk-beta-zero/evidence/public/"
PHASE = DATA + "2026-12-05-normal-column-budget/evidence/phase/"
FROZEN_FILES = {
    PUBLIC + "plan.json": "3b9a912af671df7ba4e304b5c5ebe845463b0833dc3f19f02489af1a5fa7aa1c",
    PUBLIC + "runs.jsonl.gz": "5bd2f667b8c31c1ee4bf3030434748a2e05700d73d98cc8f6b84fb09995380e3",
    PHASE + "forward/summary.json": "271b6ebfc51c0a62ef7b47d926946b00d75993fd42b147bf0444daf963124484",
    PHASE + "reverse/summary.json": "fd4eb1940d290858a94af898088edc1ec603d2c8a29e0652ad06fcbb3e4f2529",
}
RAW_SHA = "6a68e9c5ae028400330a461eb6f29e6294df012598dc5372ee6a6e042b949dda"
STOCK = "0f855fea5515161f119d48dcbfbe32cb656a20b5548a2f6ecfac33643a51de06"
HIGHS = "76ea3fc02f9d6f4e5c17d3e5c625594553eea42b7d585eefae091723e067126c"
ARMS = ("baseline", "candidate", "highs")
COMPARE = ("baseline", "highs")
CLOCKS = ("read_seconds", "solve_seconds", "verification_seconds", "total_seconds")
WALL = "quality_penalized_wall_seconds"
NUMERIC = "quality_penalized_numerical_seconds"
STAGES = ("cholmod_numeric", "normal_solve", "cholmod_solve", "rectangular_assembly")


def require(condition, message):
    if not condition:
        raise ValueError(message)


def read_json(path):
    return json.loads(path.read_bytes())


def read_inputs(root):
    for name, digest in FROZEN_FILES.items():
        with (root / name).open("rb") as stream:
            require(hashlib.file_digest(stream, "sha256").hexdigest() == digest, f"输入散列不同 {name}")
    plan = read_json(root / PUBLIC / "plan.json")
    require(plan["round"] == 265 and plan["baseline_sha256"] == STOCK and plan["highs_sha256"] == HIGHS
            and (plan["model_count"], plan["repeats"], plan["threads"], plan["sgm_shift"]) == (91, 2, 1, 10)
            and (plan["time_limit"], plan["wall_timeout"], plan["bootstrap_seed"], plan["bootstrap_draws"])
            == (5, 35, 159, 10000), "第 265 轮的固定分母、资源或评分配置不同")
    receipt = read_json(root / PUBLIC / "run-proof.json")
    require(receipt["round"] == 265 and receipt["plan_sha256"] == FROZEN_FILES[PUBLIC + "plan.json"]
            and receipt["raw_sha256"] == RAW_SHA and receipt["processes"] == 546, "已有捕获回执不同")
    raw_digest = hashlib.sha256()
    data = {}
    with gzip.open(root / PUBLIC / "runs.jsonl.gz", "rb") as stream:
        for index, (line, job) in enumerate(zip(stream, plan["jobs"], strict=True)):
            raw_digest.update(line)
            row = json.loads(line)
            entry, arm = job["entry"], job["arm"]
            key = row["model_index"], row["repetition"], row["arm"]
            require(key == (entry["model_index"], entry["repetition"], arm) and row["run_index"] == index
                    and key not in data and row["command"] == entry["command"] and row["input"] == entry["input"]
                    and row["model_sha256"] == row["model_sha256_after"] == entry["sha256"]
                    and row["solver_sha256_before"] == row["solver_sha256_after"] == plan[f"{arm}_sha256"]
                    and row["valid_process"] is row["quality_pass"] is True
                    and row["configuration_matches"] is True
                    and row[WALL] == row["elapsed_wall_seconds"] and row[NUMERIC] == row["numerical_seconds"],
                    f"固定原件身份、既有验收或罚分字段不同 {key}")
            data[key] = row
    require(raw_digest.hexdigest() == RAW_SHA and len(data) == 546, "原始进程或覆盖发生变化")

    phase = []
    for order in ("forward", "reverse"):
        summary = read_json(root / PHASE / f"{order}/summary.json")
        require(summary["round"] == 262 and summary["role"] == "diagnostic_only"
                and summary["reverse"] == (order == "reverse") and summary["qualified_pairs"] == 91
                and summary["all_pairs_qualified"] is True, "第 262 轮阶段报告的范围不同")
        by_model = {row["model_index"]: row for row in summary["models"]}
        require(len(summary["models"]) == len(by_model) == 91
                and all(by_model[i]["input"] == data[i, 0, "baseline"]["input"]
                        and by_model[i]["qualified"] is True
                        and by_model[i]["arms"]["baseline"]["quality_pass"] is True for i in range(91)),
                "阶段报告的模型、覆盖或资格不同")
        phase.append(by_model)
    return data, phase


def sgm_ms(values):
    values = list(values)
    return 10000 * math.expm1(math.fsum(math.log1p(seconds / 10) for seconds in values) / len(values))


def gap_parts(stock, highs):
    wall_delta = stock[WALL] - highs[WALL]
    log_delta = math.log1p(stock[WALL] / 10) - math.log1p(highs[WALL] / 10)
    slope = log_delta / wall_delta if wall_delta else 1 / (10 + stock[WALL])
    measured = {key: stock["report"]["timings"][key] - highs["report"]["timings"][key] for key in CLOCKS[:-1]}
    measured["outside_read_solve_verification"] = wall_delta - math.fsum(measured.values())
    return {"all": log_delta, **{key: value * slope for key, value in measured.items()}}


def compare(data):
    arms = {}
    for arm in ARMS:
        rows = [data[i, j, arm] for i in range(91) for j in range(2)]
        arms[arm] = {
            "valid": sum(row["valid_process"] for row in rows), "quality": sum(row["quality_pass"] for row in rows),
            "wall_ms": sgm_ms(row[WALL] for row in rows), "numerical_ms": sgm_ms(row[NUMERIC] for row in rows),
            "reported_clocks_ms": {key: sgm_ms(row["report"]["timings"][key] for row in rows) for key in CLOCKS},
        }
    models = []
    for i in range(91):
        stock, highs = ([data[i, j, arm] for j in range(2)] for arm in COMPARE)
        counts = {row["report"]["simplex_iterations"] for row in highs}
        require(len(counts) == 1 and next(iter(counts)) > 0
                and all(row["report"]["options"]["highs"] == {"solver": "choose", "presolve": "choose",
                                                              "run_crossover": "on"}
                        and row["stderr"] == "" for row in highs), "HiGHS 路径或重复迭代计数不同")
        parts = [gap_parts(a, b) for a, b in zip(stock, highs, strict=True)]
        projected = {name: math.fsum(part[name] for part in parts) for name in parts[0]}
        require(abs(projected["all"] - math.fsum(v for k, v in projected.items() if k != "all")) < 1e-14,
                "分项未回到同批移位对数差")
        report = stock[0]["report"]
        model = report["model"]
        a, b = (statistics.fmean(row[WALL] for row in group) * 1000 for group in (stock, highs))
        models.append({
            "model_index": i, "name": model["name"], "rows": model["rows"], "columns": model["columns"],
            "nonzeros": model["nonzeros"], "same_batch_highs_simplex_iterations": next(iter(counts)),
            "formal_hsd_iterations": report["ipm_iterations"], "formal_factorizations": report["ipm_factorizations"],
            "formal_factor_backend": report["ipm_factor_backend"],
            "mean_formal_highs_wall_ms": [a, b], "mean_wall_gap_ms": a - b, "paired_log_gap": projected,
        })
    names = models[0]["paired_log_gap"]
    total = {field: math.fsum(model["paired_log_gap"][field] for model in models) for field in names}
    bins = []
    for lo, hi in ((0, 1024), (1024, 8192), (8192, 32768), (32768, None)):
        group = [m for m in models if lo <= m["nonzeros"] and (hi is None or m["nonzeros"] < hi)]
        indices = [m["model_index"] for m in group]
        gap = math.fsum(m["paired_log_gap"]["all"] for m in group)
        bins.append({
            "nonzero_range": [lo, hi], "models": len(indices),
            "formal_wins": sum(m["paired_log_gap"]["all"] < 0 for m in group),
            "wall_sgm10_ms": {arm: sgm_ms(data[i, j, arm][WALL] for i in indices for j in range(2))
                              for arm in COMPARE},
            "paired_log_gap": gap, "share_of_net_log_gap_pct": 100 * gap / total["all"],
            "median_simplex_iterations": statistics.median(m["same_batch_highs_simplex_iterations"] for m in group),
            "median_hsd_iterations": statistics.median(m["formal_hsd_iterations"] for m in group),
        })
    return {
        "arms": arms, "models": models, "nonzero_bins": bins,
        "formal_model_wins": sum(m["paired_log_gap"]["all"] < 0 for m in models),
        "paired_log_gap": total,
        "gap_share_pct": {key: 100 * number / total["all"] for key, number in total.items() if key != "all"},
        "largest_positive_gap_indices": [m["model_index"] for m in sorted(
            models, key=lambda model: -model["paired_log_gap"]["all"])[:3]],
        "formal_presolve_routes": dict(Counter(data[i, j, "baseline"]["presolve_marker"]["route"]
                                               for i in range(91) for j in range(2))),
        "formal_factor_backends": dict(Counter(m["formal_factor_backend"] for m in models)),
    }


def bootstrap_wall(data):
    logs = {arm: [statistics.fmean(math.log1p(data[i, j, arm][WALL] / 10) for j in range(2))
                  for i in range(91)] for arm in COMPARE}
    rng = random.Random(159)
    ratios, shifted_ratios = [], []
    for _ in range(10000):
        sample = rng.choices(range(91), k=91)
        a, b = (10 * math.expm1(statistics.fmean(logs[arm][i] for i in sample)) for arm in COMPARE)
        ratios.append(a / b)
        shifted_ratios.append((10 + a) / (10 + b))
    return {"draws": 10000, "seed": 159, "unit": "paired_model_with_both_repeats",
            "sgm10_ratio_ci95": [sorted(ratios)[i] for i in (249, 9749)],
            "shifted_cost_ratio_ci95": [sorted(shifted_ratios)[i] for i in (249, 9749)]}


def project_cost(row_indexed, arms, phase):
    target = arms["highs"]["wall_ms"]
    stage_cost = {name: [statistics.fmean(
        rows[i]["arms"]["baseline"]["stages"].get(name, {}).get("exclusive_ns", 0) / 1e9 for rows in phase)
        for i in range(91)] for name in STAGES}
    biggest = sorted(range(91), key=lambda i: -stage_cost["cholmod_numeric"][i])[:2]
    output = {}
    scenarios = [(name,) for name in STAGES] + [STAGES[:2], STAGES]
    for names in scenarios:
        costs = [math.fsum(stage_cost[name][i] for name in names) for i in range(91)]
        values = {}
        for scope, held in (("all", set()), ("two_largest_factor_cost_held_fixed", set(biggest))):
            def projected(fraction):
                return sgm_ms(max(0., row_indexed[i, j, "baseline"][WALL]
                                  - (0 if i in held else fraction * costs[i]))
                              for i in range(91) for j in range(2))

            free = projected(1)
            infimum = None
            if free <= target:
                low, high = 0., 1.
                for _ in range(52):
                    mid = (low + high) / 2
                    if projected(mid) <= target:
                        high = mid
                    else:
                        low = mid
                infimum = high
            values[scope] = {"zero_stage_cost_sgm10_ms": free, "fraction_to_equal_highs": infimum}
        output["+".join(names)] = {"historical_stage_batch_ms": 1000 * math.fsum(costs), **values}

    upper = {}
    for name in ("presolve_preparation_recovery", "verification"):
        def measured(row):
            if name == "verification":
                return row["report"]["timings"]["verification_seconds"]
            return math.fsum(row["presolve_marker"]["timings"][x] for x in ("presolve", "preparation", "recovery"))

        upper[name] = sgm_ms(max(0., row_indexed[i, j, "baseline"][WALL]
                                - measured(row_indexed[i, j, "baseline"]))
                            for i in range(91) for j in range(2))
    return {"largest_factor_model_indices": biggest, "scope": "R262_stock_observed_cost_on_R265_fixed_wall",
            "quality_preserved": True, "stages": output, "within_r265_zero_cost_upper_bound_ms": upper}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--repo", type=Path, default=ROOT)
    options = parser.parse_args()
    data, phase = read_inputs(options.repo.resolve())
    result = compare(data)
    result.update(round=266, role="historical_diagnostic_only", fixed_comparison_round=265, stage_profile_round=262,
                  scoring_shift_seconds=10, measured_public_accuracy_changed=False, timed_solves=0,
                  locked_inputs_sha256=FROZEN_FILES, r265_uncompressed_raw_sha256=RAW_SHA,
                  paired_bootstrap=bootstrap_wall(data), projection=project_cost(data, result["arms"], phase))
    print(json.dumps(result, ensure_ascii=False, allow_nan=False, indent=2))


if __name__ == "__main__":
    main()
