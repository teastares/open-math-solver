"""逐模型配对剖析同一生产程序，完整保存正式诊断与现有分阶段计时。"""

import argparse
import copy
import fnmatch
import json
import math
from pathlib import Path
import statistics
import sys


ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "scripts"))
import replay_lp_protocol as protocol


STAGES = (
    "total", "canonicalize", "kkt_setup", "normal_setup", "symbolic_analysis", "factor",
    "normal_factor", "rectangular_assembly", "explicit_gram_assembly", "cholmod_numeric",
    "factor_check", "hsd_constant_direct", "hsd_direction_direct", "direct", "normal_solve",
    "cholmod_solve", "preconditioner", "hsd_column_product", "hsd_true_product", "coupled",
    "point_update", "assess_homogeneous", "verify_local", "initialize", "run_homogeneous",
    "corrector_rhs", "homogeneous_step", "cone_multiply", "cone_transpose_multiply",
    "cholmod_factor_adapter", "solve_factored", "presolve_control", "dot", "norm", "axpy",
)
PROFILE_PREFIX = "V112_PROFILE "
FIELDS = {"inclusive_ns", "exclusive_ns", "started", "completed", "unwound"}
PARENT_SHA = "bd17fbcb547372c708e18af4c713a16ee5f124b7ad72748331ae0bc8fa727960"
TIMES = (
    "presolve_marker/timings", "presolve_marker/oracle/total_seconds", "presolve_marker/oracle/events/*/timings",
    "crossover_marker/gate_seconds", "crossover_marker/norm_seconds", "crossover_marker/last/scope_seconds",
    "crossover_marker/last/verification_seconds_total", "crossover_marker/last/stats/projection/seconds",
    "crossover_marker/last/warm/stats/projection/seconds",
) + tuple("crossover_marker/last/stats/" + name + "_seconds" for name in (
    "prepare", "load", "crossover", "get", "native_scope", "verification", "total",
)) + tuple("crossover_marker/last/stats/native_info/time_" + name for name in (
    "total", "ipm1", "ipm2", "starting_basis", "crossover", "kkt_factorize", "kkt_solve", "maxvol", "cr1", "cr1_AAt",
    "cr1_pre", "cr2", "cr2_NNt", "cr2_B", "cr2_Bt", "ftran", "btran", "lu_invert", "lu_update", "symb_invert",
)) + tuple("crossover_marker/last/warm/stats/" + name + "_seconds" for name in (
    "pricing", "rebuild", "dual_check", "dual_pricing", "verification", "total",
)) + tuple("crossover_marker/last/warm/stats/" + name + "/seconds" for name in (
    "init", "factor", "solve_n", "solve_t", "ftran", "btran", "update", "dual_row_solve",
))
DYNAMIC = ("presolve_marker/native/time_limit", "crossover_marker/last/stats/native_time_limit")
PRIVATE = ("presolve_marker", "energy_marker", "coupled_marker", "crossover_marker", "factor_reuse_marker")
PARTITIONS = {
    "numeric_and_assembly": ("factor", "normal_factor", "rectangular_assembly", "explicit_gram_assembly",
                             "cholmod_numeric", "factor_check", "cholmod_factor_adapter"),
    "direct_and_recovery": ("hsd_constant_direct", "hsd_direction_direct", "direct", "normal_solve",
                            "cholmod_solve", "solve_factored"),
    "direction_search": ("preconditioner", "hsd_column_product", "hsd_true_product", "coupled", "dot", "norm", "axpy"),
    "kkt_setup": ("kkt_setup", "normal_setup", "symbolic_analysis"),
}


def check_profile(stderr, enabled):
    lines = [line for line in stderr.splitlines() if line.startswith(PROFILE_PREFIX.rstrip())]
    if len(lines) != int(enabled) or any(not line.startswith(PROFILE_PREFIX) for line in lines):
        raise ValueError("分层计时标记数量不符")
    if not enabled:
        return None

    def unique(pairs):
        result = dict(pairs)
        if len(result) != len(pairs):
            raise ValueError("分层计时标记存在重复字段")
        return result

    value = json.loads(lines[0][len(PROFILE_PREFIX):], object_pairs_hook=unique,
                       parse_constant=protocol.benchmark.invalid_constant,
                       parse_float=protocol.benchmark.finite_json_float)
    if set(value) != {"schema", "stages", "clock_reads", "exclusive_sum_ns", "total_inclusive_ns",
                      "conserved", "stack_empty", "counts_closed"} or type(value["schema"]) is not int or value["schema"] != 1:
        raise ValueError("分层计时版本或字段不符")
    stages = value["stages"]
    if set(stages) != set(STAGES):
        raise ValueError("分层计时阶段不符")
    for name, stage in stages.items():
        if (set(stage) != FIELDS or any(type(stage[key]) is not int or stage[key] < 0 for key in FIELDS) or
                stage["exclusive_ns"] > stage["inclusive_ns"] or
                stage["started"] != stage["completed"] + stage["unwound"] or
                (not stage["started"] and (stage["inclusive_ns"] or stage["exclusive_ns"]))):
            raise ValueError(f"阶段时间或调用账本不闭合：{name}")
    integers = ("clock_reads", "exclusive_sum_ns", "total_inclusive_ns")
    if any(type(value[key]) is not int or value[key] < 0 for key in integers):
        raise ValueError("分层计时总计字段无效")
    if (any(value[key] is not True for key in ("conserved", "stack_empty", "counts_closed")) or
            stages["total"]["started"] != 1 or value["clock_reads"] != 2 * sum(stage["started"] for stage in stages.values()) or
            not value["exclusive_sum_ns"] == value["total_inclusive_ns"] == stages["total"]["inclusive_ns"] ==
            sum(stage["exclusive_ns"] for stage in stages.values())):
        raise ValueError("分层计时总计不闭合")
    return value


def freeze(parent_path, output):
    if protocol.benchmark.sha256(parent_path) != PARENT_SHA:
        raise ValueError("第129轮对照计划散列不符")
    parent = protocol.read(parent_path)
    protocol.check_protected(parent)
    entries = [job["entry"] for job in parent["jobs"] if job["arm"] == "normal" and job["entry"]["repetition"] == 0]
    models = {entry["model_index"]: entry for entry in entries}
    if len(entries) != 91 or len(models) != 91:
        raise ValueError("原固定最终集身份不符")
    jobs = []
    for model, repetition, position, variant in protocol.compare_lp.schedule(entries, 1, ("off", "on")):
        entry = copy.deepcopy(models[model["model_index"]])
        protocol.check_command(entry)
        index = entry["command"].index("--ipm-profile") + 1
        entry["command"][index] = variant
        entry["expected_options"]["ipm"]["profile"] = variant == "on"
        entry.update(repetition=repetition, position_in_pair=position)
        jobs.append(dict(enabled=variant == "on", entry=entry))
    protected = parent["protected"].copy()
    for path in [Path(__file__), parent_path, *ROOT.glob("scripts/*.py")]:
        protected[str(path.resolve())] = protocol.benchmark.sha256(path)
    plan = dict(round=130, parent_sha256=PARENT_SHA, jobs=jobs, protected=protected,
                validation_protocol=parent["validation_protocol"], time_limit=parent["time_limit"],
                wall_timeout=parent["wall_timeout"], sgm_shift=parent["sgm_shift"],
                purpose="当前生产路径同程序剖析开关对照，保留原最终模型及全部检查",
                private_clock_paths=TIMES, separate_dynamic_budget_paths=DYNAMIC,
                partitions=PARTITIONS)
    protocol.save(output, plan)


def different(a, b, path="", ignore=()):
    if any(fnmatch.fnmatchcase(path, pattern) for pattern in ignore):
        return []
    if isinstance(a, dict) and isinstance(b, dict) and a.keys() == b.keys():
        return [item for key in a for item in different(a[key], b[key], f"{path}/{key}".lstrip("/"), ignore)]
    if isinstance(a, list) and isinstance(b, list) and len(a) == len(b):
        return [item for index, (x, y) in enumerate(zip(a, b)) for item in different(x, y, f"{path}/{index}", ignore)]
    return [] if protocol.typed_equal(a, b) else [path]


def compare_pair(off, on):
    public = different(off["report"], on["report"], ignore=("timings", "options/ipm/profile"))
    private = [item for field in PRIVATE for item in different(off[field], on[field], field, TIMES + DYNAMIC)]
    dynamic = [item for field in PRIVATE for item in different(off[field], on[field], field, TIMES) if item in DYNAMIC]
    processes = ("returncode", "status", "classification", "quality_pass", "quality_failure")
    different_status = [key for key in processes if not protocol.typed_equal(off[key], on[key])]
    equivalent = (off["valid_process"] and on["valid_process"] and off["quality_pass"] and on["quality_pass"] and
                  not public and not private and not different_status)
    return dict(model_index=off["model_index"], input=off["input"], public_differences=public,
                private_differences=private, dynamic_budget_differences=dynamic,
                process_differences=different_status, equivalent_path=equivalent)


def summarize(rows, plan):
    pairs = []
    for first, second in zip(rows[::2], rows[1::2], strict=True):
        if first["model_index"] != second["model_index"] or first["profile_enabled"] == second["profile_enabled"]:
            raise ValueError("开关配对顺序或身份不符")
        off, on = (second, first) if first["profile_enabled"] else (first, second)
        pairs.append(compare_pair(off, on))
    on_rows = [row for row in rows if row["profile_enabled"] and row["profile"] is not None]
    matched = {pair["model_index"] for pair in pairs if pair["equivalent_path"]}

    def stages(items):
        total = sum(row["profile"]["total_inclusive_ns"] for row in items)
        result = {name: {field: sum(row["profile"]["stages"][name][field] for row in items) for field in sorted(FIELDS)}
                  for name in STAGES}
        for value in result.values():
            value["percent_of_profile"] = 100 * value["exclusive_ns"] / total if total else None
        partitions = {name: sum(result[stage]["exclusive_ns"] for stage in names) for name, names in PARTITIONS.items()}
        return dict(models=len(items), total_ns=total, stages=result, exclusive_partitions_ns=partitions)

    def metrics(enabled):
        arm = [row for row in rows if row["profile_enabled"] == enabled]
        return dict(valid=sum(row["valid_process"] for row in arm), passed=sum(row["quality_pass"] for row in arm),
                    wall_sgm10=protocol.compare_lp.shifted_geometric_mean([row["quality_penalized_wall_seconds"] for row in arm]),
                    numerical_sgm10=protocol.compare_lp.shifted_geometric_mean([row["quality_penalized_numerical_seconds"] for row in arm]))

    return dict(runs=len(rows), valid=sum(row["valid_process"] for row in rows), equivalent_path_pairs=len(matched),
                pairs_with_dynamic_budget_differences=sum(bool(pair["dynamic_budget_differences"]) for pair in pairs),
                off=metrics(False), on=metrics(True), all_profiles=stages(on_rows),
                equivalent_path_profiles=stages([row for row in on_rows if row["model_index"] in matched]), pairs=pairs)


def run(plan_path, directory):
    plan = protocol.read(plan_path)
    plan_sha = protocol.benchmark.sha256(plan_path)
    protocol.check_protected(plan)
    validator = protocol.load_validator(plan)
    directory.mkdir(parents=True, exist_ok=False)
    original_unknown = protocol.unknown_marker

    # 原始 stderr 保留。只让正式记录器忽略由独立严格校验器处理的计时标记。
    protocol.unknown_marker = lambda stderr: original_unknown("\n".join(
        line for line in stderr.splitlines() if not line.startswith(PROFILE_PREFIX)))
    rows = []
    raw = directory / "runs.jsonl"
    try:
        with raw.open("x", encoding="utf-8") as stream:
            for index, job in enumerate(plan["jobs"]):
                enabled = job["enabled"]
                row = protocol.execute(job["entry"], plan, index, validator)
                row.update(profile_enabled=enabled, profile=None, profile_error=None)
                try:
                    row["profile"] = check_profile(row["stderr"], enabled)
                except (ValueError, TypeError, KeyError, AttributeError) as error:
                    row.update(profile_error=str(error), valid_process=False, quality_pass=False,
                               quality_failure="invalid_profile", quality_penalized_wall_seconds=plan["wall_timeout"],
                               quality_penalized_numerical_seconds=plan["time_limit"])
                rows.append(row)
                stream.write(json.dumps(row, ensure_ascii=False, allow_nan=False) + "\n")
                stream.flush()
                if (index + 1) % 20 == 0:
                    print(f"已记录 {index + 1}/{len(plan['jobs'])}", flush=True)
    finally:
        protocol.unknown_marker = original_unknown
    protocol.check_protected(plan)
    if protocol.benchmark.sha256(plan_path) != plan_sha:
        raise ValueError("冻结计划在执行期间变化")
    result = summarize(rows, plan)
    result.update(plan_sha256=plan_sha, raw_sha256=protocol.benchmark.sha256(raw))
    protocol.save(directory / "summary.json", result)
    print(json.dumps({key: result[key] for key in ("runs", "valid", "equivalent_path_pairs", "off", "on")}, ensure_ascii=False))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("phase", choices=("freeze", "run"))
    parser.add_argument("input", type=Path)
    parser.add_argument("output", type=Path)
    args = parser.parse_args()
    (freeze if args.phase == "freeze" else run)(args.input.resolve(), args.output.resolve())
