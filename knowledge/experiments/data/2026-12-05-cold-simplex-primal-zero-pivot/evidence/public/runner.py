"""第 271 轮冷单纯形精确零步的四组公开诊断与独立复算。"""

import argparse
from collections import Counter
from contextlib import contextmanager
from copy import deepcopy
from hashlib import file_digest
from importlib.util import module_from_spec, spec_from_file_location
import json
import os
from pathlib import Path
import sys
from types import SimpleNamespace
from uuid import uuid4

sys.dont_write_bytecode = True
HERE = Path(__file__).resolve().parent
ROUND = HERE.parent
ROOT = HERE.parents[2]
PRIOR = ROOT / ".tools/solver-r270-20261205"
PRIOR_DRIVER = PRIOR / "public/performance.py"
PRIOR_PLAN = PRIOR / "public/unprofiled.json"
PRIOR_RAW = PRIOR / "public/unprofiled-run/runs.jsonl"
PRIOR_REPLAY = PRIOR / "public/unprofiled-run/replay-proof.json"
PRIOR_BUILD = PRIOR / "unprofiled-candidate/proof.json"
PINS = {
    PRIOR_DRIVER: "7b17483ab9758961aaecd89ebd68064e41e199778539c9734093e55d6fc0b320",
    PRIOR_PLAN: "41a2ef6e597dcb9f320d6e611d97dde559c227d2a24870cd05451be14cf42a0f",
    PRIOR_RAW: "75aadd13d1399afd11f5227fea8e61c3a9dd414db00a1971a9d99ed0cfb5ad7e",
    PRIOR_REPLAY: "573a5405a19f3ccc2b3e9ed056a8cff4b4bf448eea0e287c8acfcde1025140dc",
    PRIOR_BUILD: "730e6c42e74c5284b51016820e332a100dc983acc69a96c83453687f8389d250",
}
MODE_ENV = "SOLVER_COLD_ZERO_TIE"
VERSION = "cold-simplex-r271-diagnostic"
STAGE = "full_lp_diagnostic"
TOKEN = uuid4().hex
ARMS = {
    "presolve_on_observe": ("presolve_on", "observe"),
    "presolve_on_apply": ("presolve_on", "apply"),
    "presolve_off_observe": ("presolve_off", "observe"),
    "presolve_off_apply": ("presolve_off", "apply"),
}
ORDERS = ((0, 1, 3, 2), (2, 3, 1, 0), (1, 2, 0, 3), (3, 0, 2, 1))
TIE_COUNTS = ("at_risk", "qualified", "applied", "singular_at_risk", "singular_with_alternative",
              "qualified_old_not_at_bound", "qualified_new_not_at_bound")

with PRIOR_DRIVER.open("rb") as stream:
    if file_digest(stream, "sha256").hexdigest() != PINS[PRIOR_DRIVER]:
        raise ValueError("第 270 轮冻结驱动身份变化")
spec = spec_from_file_location("r271_r270_frozen", PRIOR_DRIVER)
prior = module_from_spec(spec)
spec.loader.exec_module(prior)
require, read, save, protect, sha = prior.require, prior.read, prior.save, prior.protect, prior.sha


def bind_build(locks, digest, engine):
    directory = ROUND / "diagnostic"
    receipt = protect(locks, directory / "proof.json", digest)
    proof = read(receipt)
    require(proof["round"] == 271 and proof["role"] == "isolated_cold_zero_tie_relink"
            and proof["mode"] == "unprofiled" and proof["passed"] is True and proof["timed"] is False
            and proof["formal_sha256"] == engine.CURRENT_SHA
            and proof["formal_graph_sha256"] == prior.scoring.GRAPH_SHA
            and proof["formal_object_sha256"] == prior.scoring.FORMAL_OBJECT_SHA
            and (proof["formal_source_count"], proof["formal_release_count"]) == (159, 5)
            and proof["compile_returncode"] == 0, "诊断构建凭据不同")
    for key in ("exe", "object", "deps", "link_map"):
        require(protect(locks, proof[key], proof[f"{key}_sha256"]).parent == directory, f"构建文件越界 {key}")
    require(Path(proof["exe"]) == directory / "solver-r271.exe", "实际诊断文件名不同")
    require(proof["profile_path"] is None and proof["profile_sha256"] is None
            and not any(flag.startswith(("-fprofile-use", "-fprofile-generate")) for flag in proof["compile_argv"]),
            "同一诊断程序混入了 PGO 配置")
    require(proof["parent_build_proof"] == str(PRIOR_BUILD)
            and proof["parent_build_proof_sha256"] == PINS[PRIOR_BUILD]
            and proof["runtime_switch"] == {"name": MODE_ENV, "values": ["observe", "apply"]},
            "父诊断构建或运行时选择凭据不同")
    archive = proof["archive"]
    old_build = read(PRIOR_BUILD)
    require(proof["reference_exe"] == old_build["exe"]
            and proof["reference_exe_sha256"] == old_build["exe_sha256"], "父诊断程序身份不同")
    owners = {"ipm": "ipm", "simplex": "simplex", "original_cold": "simplex", "original_warm": "simplex",
              "diagnostic_cold": "ipm", "diagnostic_warm": "ipm"}
    require(proof["entry_owners"].keys() == owners.keys()
            and all(proof["entry_owners"][name]["owner"] == owner and proof["entry_owners"][name]["symbols"]
                    for name, owner in owners.items()), "正式与诊断代码所有权不能分离")
    require(archive["members"] == old_build["archive"]["members"]
            and archive["unchanged_member_sha256"] == old_build["archive"]["unchanged_member_sha256"]
            and protect(locks, archive["path"], archive["sha256"]).parent == directory
            and proof["original_simplex"] == old_build["original_simplex"]
            and proof["formal_compile_argv"] == old_build["formal_compile_argv"],
            "诊断以外的原对象或原编译参数发生变化")
    protect(locks, directory / "compile.log", proof["compile_log_sha256"])
    for inputs in (proof["locked_inputs"], proof["original_simplex"]):
        for name, expected in inputs.items():
            protect(locks, name, expected)
    argv = proof["compile_argv"]
    require(argv.count("-ivfsoverlay") == 1, "诊断构建未使用唯一源码覆盖")
    overlay = protect(locks, argv[argv.index("-ivfsoverlay") + 1], proof["overlay_sha256"])
    roots = read(overlay)["roots"]
    expected_roots = {ROOT / name for name in ("src/ipm.cpp", "include/solver/detail/warm_cleanup.hpp",
                                               "include/solver/detail/cold_simplex.hpp")}
    require(len(roots) == 3 and {Path(root["name"]).resolve() for root in roots} == expected_roots,
            "诊断源码覆盖范围不同")
    require(set(proof["overlay_files"]) == {str(Path(root["external-contents"]).resolve()) for root in roots},
            "诊断源码与内容凭据不同")
    for root in roots:
        source = Path(root["external-contents"]).resolve()
        require(source.is_relative_to(ROUND) and str(source) in proof["locked_inputs"],
                "隔离候选源未绑定到构建凭据")
        require(proof["overlay_files"][str(source)] == proof["locked_inputs"][str(source)], "隔离覆盖身份不一致")
        if Path(root["name"]).resolve() == ROOT / "src/ipm.cpp":
            protect(locks, source, proof["candidate_source_sha256"])
    return proof


def schedule(old_jobs, exe):
    keys = tuple(ARMS)
    originals = {(job["arm"], job["entry"]["model_index"], job["entry"]["repetition"]): job for job in old_jobs}
    require(set(originals) == {(arm, model, repeat) for arm in prior.ARMS for model in range(91) for repeat in range(2)}
            and len(old_jobs) == len(originals), "既有诊断计划的分母不同")
    jobs = []
    for model in range(91):
        for repeat in range(2):
            for position, column in enumerate(ORDERS[(2 * model + repeat) % len(ORDERS)]):
                arm = keys[column]
                presolve, mode = ARMS[arm]
                job = deepcopy(originals[presolve, model, repeat])
                require(job["environment"] == {}, "计划混入额外叶环境")
                job.update(arm=arm, cold_tie_mode=mode)
                entry = job["entry"]
                entry.update(backend_version=VERSION, position_in_pair=position)
                entry["command"][0] = exe
                jobs.append(job)
    positions = Counter((job["arm"], job["entry"]["position_in_pair"]) for job in jobs)
    pair_orders = Counter()
    for begin in range(0, len(jobs), len(keys)):
        order = [job["arm"] for job in jobs[begin:begin + len(keys)]]
        pair_orders.update((left, right) for i, left in enumerate(order) for right in order[i + 1:])
    require(len(jobs) == 728 and len(positions) == 16 and set(positions.values()) == {45, 46}
            and len(pair_orders) == 12 and set(pair_orders.values()) == {91}, "四组执行位置未配平")
    return jobs


def make_plan(digest):
    base, engine, _, _, locks = prior.scoring.previous.sibling.base.context()
    for path, expected in PINS.items():
        protect(locks, path, expected)
    protect(locks, Path(__file__))
    parent, replay = read(PRIOR_PLAN), read(PRIOR_REPLAY)
    require(parent["round"] == replay["round"] == 270 and replay["fully_identical"] is True
            and parent["scored"] is replay["scored"] is False
            and replay["plan_sha256"] == PINS[PRIOR_PLAN] and replay["raw_sha256"] == PINS[PRIOR_RAW]
            and parent["repo"] == str(ROOT)
            and parent["current_host_identity_sha256"] == base["current_host_identity_sha256"]
            and all(parent[key] == value for key, value in engine.RESOURCES.items()),
            "第 270 轮计划、原件或主机身份不同")
    # 保持 R270 运行时原有的只读绑定，包括模型、裁判和程序。
    engine.p.check_protected(parent)
    require(all(locks[key] == parent["protected"][key] for key in locks.keys() & parent["protected"].keys()),
            "两份受保护输入的散列冲突")
    locks.update(parent["protected"])
    proof = bind_build(locks, digest, engine)
    plan = {key: parent[key] for key in (*engine.RESOURCES, "repo", "validation_protocol",
                                        "current_host_identity_sha256")}
    for arm in ARMS:
        plan.update({arm: proof["exe"], f"{arm}_sha256": proof["exe_sha256"]})
    jobs = schedule(parent["jobs"], proof["exe"])
    for job in jobs:
        engine.p.check_command(job["entry"])
    plan.update(round=271, role="diagnostic_only", stage=STAGE, scored=False, preflight_only=False,
                build_proof_sha256=digest, compiler_profile_mode="unprofiled", protected=locks,
                schedule_parent_sha256=PINS[PRIOR_PLAN], prior_raw_sha256=PINS[PRIOR_RAW],
                environment_factor=MODE_ENV, jobs=jobs)
    engine.p.check_protected(plan)
    return plan, engine


def cold_tie_valid(tie, mode):
    if not isinstance(tie, dict) or set(tie) != {"mode", *TIE_COUNTS} or tie["mode"] != mode:
        return False
    if not all(type(tie[name]) is int and 0 <= tie[name] <= prior.MAX_STEPS for name in TIE_COUNTS):
        return False
    return (tie["applied"] == (tie["qualified"] if mode == "apply" else 0)
            and max(tie["qualified"], tie["singular_at_risk"]) <= tie["at_risk"]
            and tie["singular_with_alternative"] <= min(tie["qualified"], tie["singular_at_risk"])
            and tie["qualified_old_not_at_bound"] <= tie["qualified"]
            and tie["qualified_new_not_at_bound"] <= tie["qualified"])


def validator_for(protocol, standard, mode):
    from_prior = prior.make_cold_validator(protocol, standard)

    def valid_process(row):
        report = row.get("report")
        if not isinstance(report, dict) or row.get("configuration_matches") is not True:
            return False
        if any(row.get(f"{name}_marker_error") is not None for name in ("presolve", "coupled", "energy")):
            return False
        marker = prior.route_marker(row, protocol)
        if marker is None or "phase" not in marker or not cold_tie_valid(marker.get("zero_tie"), mode):
            return False
        cold = {key: value for key, value in marker.items() if key != "zero_tie"}
        presolve = report["options"]["ipm"]["presolve"]
        if not prior.phase_marker_valid(cold, report, presolve, protocol):
            return False
        primary = row.get("presolve_marker") or {}
        if primary.get("enabled") is not presolve:
            return False
        if presolve and primary.get("route") in ("original", "reduced", "empty") and cold["route"] != primary["route"]:
            return False
        if type(report.get("schema_version")) is not int or report["schema_version"] != 1:
            return False
        if report.get("backend") != "ipm" or report.get("backend_version") != VERSION:
            return False
        if any(key.startswith("ipm_") and value not in (None, 0) for key, value in report.items()):
            return False
        if standard.valid_process(row):
            return True
        # 沿用冷单纯形在第 270 轮的诚实失败分类，质量和惩罚仍由公共裁判决定。
        status = report.get("status")
        if status not in prior.FAILURE_CODES or (row.get("returncode"), row.get("classification")) != prior.FAILURE_CODES[status]:
            return False
        if row.get("error") is not None or row.get("status") != status or report.get("has_solution") is not False:
            return False
        timing = report.get("timings") or {}
        return (report.get("model", {}).get("is_mip") is False
                and protocol.benchmark.classify(row["returncode"], report) == row["classification"]
                and all(protocol.benchmark.finite_real(timing.get(key)) and timing[key] >= 0
                        for key in ("read_seconds", "solve_seconds", "verification_seconds", "total_seconds"))
                and protocol.benchmark.finite_real(row["elapsed_wall_seconds"]) and row["elapsed_wall_seconds"] > 0
                and protocol.benchmark.finite_real(row["numerical_seconds"]) and row["numerical_seconds"] >= 0)
    return SimpleNamespace(inspect_markers=from_prior.inspect_markers, valid_process=valid_process)


def child_environment(engine, arm):
    return {**engine.expected_child_environment("candidate"), MODE_ENV: ARMS[arm][1]}


@contextmanager
def child_launch(engine, job):
    mode = job["cold_tie_mode"]
    command = job["entry"]["command"]
    require(mode == ARMS[job["arm"]][1], "运行模式与固定臂不同")
    with engine.child_launch(engine.p, command, "candidate", job["environment"]) as baseline:
        invoke = engine.p.subprocess.run
        observed = {}

        def spawn(argv, *args, **kwargs):
            supplied = kwargs.get("env")
            require(not observed and list(argv) == list(command) and isinstance(supplied, dict)
                    and MODE_ENV not in {key.upper() for key in supplied}, "实际子进程存在额外模式或不是固定入口")
            kwargs["env"] = {**supplied, MODE_ENV: mode}
            observed[MODE_ENV] = kwargs["env"][MODE_ENV]
            try:
                return invoke(argv, *args, **kwargs)
            finally:
                observed.update(baseline)
        engine.p.subprocess.run = spawn
        try:
            yield observed
            require(observed == child_environment(engine, job["arm"]), "实际子进程环境与冻结模式不同")
        finally:
            engine.p.subprocess.run = invoke


def capture(plan, engine, path, output):
    require(not output.exists() and not any(
            name.upper().startswith(("SOLVER_NORMAL_", "SOLVER_AAT_UPDATE_OBSERVATION_", "SOLVER_R", "SOLVER_V"))
            or name.upper() in ("LLVM_PROFILE_FILE", MODE_ENV) for name in os.environ), "已有输出或外部运行开关")
    raw = output / "runs.jsonl"
    plan_hash = sha(path)
    worker = engine.old.imported(engine.WORKER, "r271_frozen_lp_worker")
    standard = engine.p.load_validator(plan)
    validators = {mode: validator_for(engine.p, standard, mode) for mode in ("observe", "apply")}
    with engine.share().hold_readonly([path, plan[next(iter(ARMS))]]):
        engine.p.check_protected(plan)
        output.mkdir(parents=True, exist_ok=False)
        with raw.open("x", encoding="utf-8", newline="\n") as stream:
            for index, job in enumerate(plan["jobs"]):
                with child_launch(engine, job) as actual:
                    row = worker.execute(job, plan, index, validators[job["cold_tie_mode"]], engine.p)
                row["actual_child_environment"] = actual
                row["cold_route"] = prior.route_marker(row, engine.p)
                stream.write(json.dumps(row, ensure_ascii=False, allow_nan=False) + "\n")
                stream.flush()
                if (index + 1) % 60 == 0 or index + 1 == len(plan["jobs"]):
                    print(f"{index + 1}/{len(plan['jobs'])}", flush=True)
            os.fsync(stream.fileno())
        engine.p.check_protected(plan)
        require(sha(path) == plan_hash, "诊断期间冻结计划变化")
    save(output / "run-proof.json", dict(round=271, role="diagnostic_only", scored=False, stage=STAGE,
         process_token=TOKEN, plan_sha256=plan_hash, raw_sha256=sha(raw), raw_path=str(raw),
         processes=len(plan["jobs"]), environment_factor=MODE_ENV,
         image_sha256={arm: plan[f"{arm}_sha256"] for arm in ARMS}))



def row_details(row):
    report = row["report"] or {}
    marker = row["cold_route"] or {}
    phase = marker.get("phase")
    warm = marker.get("stats") or {}
    phase_state = ("not_observed" if not isinstance(phase, dict) else
                   "restored" if phase["objective_restored"] else
                   "started_without_restore" if phase["feasibility_started"] else "not_started")
    return {
        "run_index": row["run_index"], "model_index": row["model_index"], "repetition": row["repetition"],
        "input": row["input"], "returncode": row["returncode"], "process_error": row["error"],
        "diagnostic_process_valid": row["valid_process"], "classification": row["classification"],
        "status": row["status"], "quality_pass": row["quality_pass"], "quality_failure": row["quality_failure"],
        "route": marker.get("route"), "warm_status": marker.get("warm_status"), "warm_stage": warm.get("stage"),
        "local_accepted": marker.get("local_accepted"), "simplex_iterations": report.get("simplex_iterations"),
        "message": report.get("message"), "phase": phase, "phase_state": phase_state, "tie": marker.get("zero_tie"),
        "warm": {name: warm.get(name) for name in ("steps_started", "steps_completed", "dual_steps_completed",
                 "last_pivot", "ftran", "update", "pricing_seconds", "rebuild_seconds", "total_seconds")},
        "timings": report.get("timings"), "wall_budget_exceeded": row["wall_budget_exceeded"],
        "numerical_budget_exceeded": row["numerical_budget_exceeded"],
        "penalized_wall_seconds": row["quality_penalized_wall_seconds"],
        "penalized_numerical_seconds": row["quality_penalized_numerical_seconds"],
    }


def summarize_arm(rows, plan, engine):
    details = [row_details(row) for row in rows]
    phase_counts, tie_counts = Counter(), Counter()
    tie_models = {key: set() for key in TIE_COUNTS}
    phase_outcomes = Counter()
    for row in details:
        valid, phase, tie = (row[key] for key in ("diagnostic_process_valid", "phase", "tie"))
        phase_outcomes[f"{row['phase_state']}/{'pass' if row['quality_pass'] else 'fail'}"] += 1
        if valid and isinstance(phase, dict):
            phase_counts.update(dict(records=1, feasibility_started=phase["feasibility_started"],
                                     feasibility_steps=phase["feasibility_steps"], objective_restored=phase["objective_restored"],
                                     restored_and_quality=phase["objective_restored"] and row["quality_pass"]))
        if valid and isinstance(tie, dict):
            tie_counts["records"] += 1
            for key in TIE_COUNTS:
                tie_counts[key] += tie[key]
                if tie[key] != 0:
                    tie_models[key].add(row["model_index"])
    by_model = Counter(row["model_index"] for row in details if row["quality_pass"])
    result = {
        "runs": len(rows), "quality": sum(row["quality_pass"] for row in details),
        "valid_diagnostic_processes": sum(row["diagnostic_process_valid"] for row in details),
        "all_repeats_pass_models": sum(count == plan["repeats"] for count in by_model.values()),
        "both_repeats_fail_models": plan["model_count"] - len(by_model),
        "statuses": dict(Counter(row["status"] or "no_report" for row in details)),
        "classifications": dict(Counter(row["classification"] for row in details)),
        "route_quality": dict(Counter(f"{row['route']}/{'pass' if row['quality_pass'] else 'fail'}" for row in details)),
        "failures": dict(Counter(row["quality_failure"] for row in details if not row["quality_pass"])),
        "failure_stages": dict(Counter(row["warm_stage"] or "missing" for row in details if not row["quality_pass"])),
        "phase_counts": dict(phase_counts), "phase_outcomes": dict(phase_outcomes),
        "tie_counts": dict(tie_counts), "tie_models": {key: len(models) for key, models in tie_models.items()},
        "rows": details,
    }
    for metric, field in prior.scoring.scoring.METRICS.items():
        result[f"{metric}_sgm10_seconds"] = engine.p.compare_lp.shifted_geometric_mean([row[field] for row in rows])
    return result


def compare_pair(observe, apply):
    return {"model_index": observe["model_index"], "repetition": observe["repetition"], "input": observe["input"],
            "outcome": f"{'pass' if observe['quality_pass'] else 'fail'}/{'pass' if apply['quality_pass'] else 'fail'}",
            "observe": observe["run_index"], "apply": apply["run_index"],
            "status_observe": observe["status"], "status_apply": apply["status"],
            "phase_observe": observe["phase_state"], "phase_apply": apply["phase_state"],
            "update_observe": observe["warm"]["update"], "update_apply": apply["warm"]["update"],
            "tie_observe": observe["tie"], "tie_apply": apply["tie"]}


def remove_clocks(value):
    if isinstance(value, dict):
        return {key: remove_clocks(item) for key, item in value.items()
                if key not in ("seconds", "timings") and not key.endswith("_seconds")}
    if isinstance(value, list):
        return [remove_clocks(item) for item in value]
    return value


def comparable(row):
    report = row["report"]
    if isinstance(report, dict):
        report = {key: item for key, item in report.items() if key not in ("backend_version", "timings")}
    marker = row["cold_route"]
    if isinstance(marker, dict):
        marker = remove_clocks({key: item for key, item in marker.items() if key != "zero_tie"})
    return {"report": report, "cold_route": marker,
            **{key: row[key] for key in ("status", "returncode", "classification", "error", "quality_pass", "quality_failure")}}


def differences(left, right, protocol, location=""):
    if isinstance(left, dict) and isinstance(right, dict):
        return ([f"{location}/{key}" for key in sorted(left.keys() ^ right.keys())]
                + [path for key in sorted(left.keys() & right.keys())
                   for path in differences(left[key], right[key], protocol, f"{location}/{key}")])
    if isinstance(left, list) and isinstance(right, list) and len(left) == len(right):
        return [path for index, (a, b) in enumerate(zip(left, right, strict=True))
                for path in differences(a, b, protocol, f"{location}/{index}")]
    return [] if protocol.typed_equal(left, right) else [location]


def historical_observe(keyed, protocol, models, repeats):
    with PRIOR_RAW.open(encoding="utf-8") as stream:
        records = [protocol.benchmark.strict_json(line) for line in stream]
    old = {(row["arm"], row["model_index"], row["repetition"]): row for row in records}
    require(len(records) == len(old) and set(old) == {(arm, i, j) for arm in prior.ARMS for i in models for j in repeats},
            "历史第 270 轮运行分母不同")
    result = {}
    for presolve in prior.ARMS:
        cases = []
        for i in models:
            for j in repeats:
                before, current = old[presolve, i, j], keyed[presolve + "_observe", i, j]
                require(before["input"] == current["input"] and before["model_sha256"] == current["model_sha256"],
                        "历史观察模式模型不同")
                paths = differences(comparable(before), comparable(current), protocol)
                before_count = (before["report"] or {}).get("simplex_iterations")
                after_count = (current["report"] or {}).get("simplex_iterations")
                budget = any(row["status"] == "time_limit" or row["wall_budget_exceeded"] or row["numerical_budget_exceeded"]
                             for row in (before, current))
                cases.append({"input": current["input"], "model_index": i, "repetition": j,
                              "prior_run_index": before["run_index"], "observe_run_index": current["run_index"],
                              "differences": paths, "status_prior": before["status"], "status_observe": current["status"],
                              "steps_prior": before_count, "steps_observe": after_count,
                              "budget_edge_with_different_paid_steps": bool(paths and budget and before_count != after_count)})
        result[presolve] = {"runs": len(cases), "identical": sum(not case["differences"] for case in cases),
                            "budget_edge_with_different_paid_steps": sum(case["budget_edge_with_different_paid_steps"] for case in cases),
                            "cases": cases}
    return result


def summarize(rows, plan, engine):
    standard = engine.p.load_validator(plan)
    validators = {mode: validator_for(engine.p, standard, mode) for mode in ("observe", "apply")}
    checker = SimpleNamespace(p=engine.p, expected_child_environment=lambda arm: child_environment(engine, arm))
    verify = prior.scoring.previous.verify_run_row
    keyed = {}
    for index, (row, job) in enumerate(zip(rows, plan["jobs"], strict=True)):
        key = verify(row, job, plan, index, checker, validators[job["cold_tie_mode"]])
        require(key not in keyed and engine.p.typed_equal(row["cold_route"], prior.route_marker(row, engine.p)),
                "重复原始记录或冷入口凭据不同")
        keyed[key] = row
    models, repeats = range(plan["model_count"]), range(plan["repeats"])
    require(set(keyed) == {(arm, i, j) for arm in ARMS for i in models for j in repeats}, "四组诊断分母不同")
    arms = {arm: summarize_arm([keyed[arm, i, j] for i in models for j in repeats], plan, engine) for arm in ARMS}
    by_index = {arm: {(row["model_index"], row["repetition"]): row for row in stats["rows"]}
                for arm, stats in arms.items()}
    pairs = {}
    for presolve in prior.ARMS:
        cases = []
        for i in models:
            for j in repeats:
                observe, apply = (by_index[f"{presolve}_{mode}"][i, j] for mode in ("observe", "apply"))
                require(observe["input"] == apply["input"], "组内配对模型不同")
                cases.append(compare_pair(observe, apply))
        observe_stats, apply_stats = (arms[f"{presolve}_{mode}"] for mode in ("observe", "apply"))
        pairs[presolve] = {"outcomes_observe_then_apply": dict(Counter(row["outcome"] for row in cases)),
                           "wall_sgm10_seconds_delta": apply_stats["wall_sgm10_seconds"] - observe_stats["wall_sgm10_seconds"],
                           "numerical_sgm10_seconds_delta": apply_stats["numerical_sgm10_seconds"] - observe_stats["numerical_sgm10_seconds"],
                           "cases": cases}
    return {"round": 271, "role": "diagnostic_only", "scored": False, "stage": STAGE,
            "processes": len(rows), "model_count": plan["model_count"], "repeats": plan["repeats"],
            "threads": plan["threads"], "wall_penalty_seconds": plan["wall_timeout"],
            "numerical_penalty_seconds": plan["time_limit"], "sgm_shift_seconds": plan["sgm_shift"],
            "compiler_profile_mode": plan["compiler_profile_mode"], "arms": arms, "pairs": pairs,
            "historical_observe_non_timing": historical_observe(keyed, engine.p, models, repeats),
            "historical_plan_sha256": plan["schedule_parent_sha256"], "historical_raw_sha256": plan["prior_raw_sha256"],
            "default_adopted": False, "final_stage_parity": False}


def report_text(result):
    lines = ["# 第 271 轮冷单纯形零步诊断", "",
             "同一隔离 C++ 程序在 91 个公开 LP 上单线程运行，每组每题两次，合计 728 次。"
             "采用原模型质量标准、5 秒数值预算与 35 秒墙钟限制，全量计入失败惩罚。"
             "模式开关只控制精确零步主元选择。耗时 SGM10 的平移量为 10 秒。", "",
             "| 预处理与选择 | 原模型达标 | 观察到低阈值零步 | 可改选 | 实际改选 | 奇异且有候选 | 墙钟 SGM10（毫秒） | 数值 SGM10（毫秒） |",
             "| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |"]
    labels = {"presolve_on_observe": "开 · 观察", "presolve_on_apply": "开 · 改选",
              "presolve_off_observe": "关 · 观察", "presolve_off_apply": "关 · 改选"}
    for arm, stats in result["arms"].items():
        counts = stats["tie_counts"]
        count_text = " | ".join(str(counts.get(key, 0)) for key in ("at_risk", "qualified", "applied", "singular_with_alternative"))
        lines.append(f"| {labels[arm]} | {stats['quality']}/{stats['runs']} | {count_text} | "
                     f"{1000*stats['wall_sgm10_seconds']:.3f} | {1000*stats['numerical_sgm10_seconds']:.3f} |")
    lines.extend(["", "| 预处理 | 两种模式均达标 | 仅观察达标 | 仅改选达标 | 均未达标 | R270 与观察非计时一致 | 有预算边缘且步数变化 |",
                  "| --- | ---: | ---: | ---: | ---: | ---: | ---: |"])
    for presolve, pairs in result["pairs"].items():
        counts = pairs["outcomes_observe_then_apply"]
        count_text = " | ".join(str(counts.get(key, 0)) for key in ("pass/pass", "pass/fail", "fail/pass", "fail/fail"))
        history = result["historical_observe_non_timing"][presolve]
        lines.append(f"| {'开' if presolve == 'presolve_on' else '关'} | {count_text} | "
                     f"{history['identical']}/{history['runs']} | {history['budget_edge_with_different_paid_steps']} |")
    lines.extend(["", "逐次求解状态、失败阶段、可行化与目标恢复、原始余量计数和复算差异见 summary.json。"
                  "本轮为冷启动诊断，正式公开 LP 排名沿用上一轮正式对照。"])
    return "\n".join(lines) + "\n"


def analyze(action, plan, engine, path, output):
    raw, captured = output / "runs.jsonl", output / "run-proof.json"
    summary_path, analysis_path = output / "summary.json", output / "analysis-proof.json"
    held = [path, raw, captured, PRIOR_RAW, plan[next(iter(ARMS))]]
    if action == "verify":
        held.extend([summary_path, analysis_path])
    with engine.share().hold_readonly(held):
        first = read(captured)
        plan_hash, raw_hash = sha(path), sha(raw)
        require(first["round"] == 271 and first["role"] == "diagnostic_only" and first["scored"] is False
                and first["stage"] == STAGE and first["process_token"] != TOKEN and first["plan_sha256"] == plan_hash
                and first["raw_sha256"] == raw_hash and first["raw_path"] == str(raw)
                and first["environment_factor"] == MODE_ENV and first["processes"] == len(plan["jobs"])
                and first["image_sha256"] == {arm: plan[f"{arm}_sha256"] for arm in ARMS}, "捕获凭据与原件不同")
        with raw.open(encoding="utf-8") as stream:
            rows = [engine.p.benchmark.strict_json(line) for line in stream]
        value = summarize(rows, plan, engine)
        value.update(plan_sha256=plan_hash, raw_sha256=raw_hash)
        receipt = dict(round=271, role="diagnostic_only", scored=False, process_token=TOKEN,
                       run_token=first["process_token"], plan_sha256=plan_hash, raw_sha256=raw_hash,
                       run_proof_sha256=sha(captured), parent_raw_sha256=PINS[PRIOR_RAW])
        if action == "analyze":
            save(summary_path, value)
            save(analysis_path, {**receipt, "summary_sha256": sha(summary_path)})
        else:
            analysis = read(analysis_path)
            require(engine.identical(value, read(summary_path)) and analysis["summary_sha256"] == sha(summary_path)
                    and all(analysis[key] == item for key, item in receipt.items() if key != "process_token")
                    and len({analysis["process_token"], first["process_token"], TOKEN}) == 3, "独立复算与分析不同")
            report = output / "report.md"
            with report.open("x", encoding="utf-8", newline="\n") as stream:
                stream.write(report_text(value))
            save(output / "replay-proof.json", {**receipt, "fully_identical": True,
                 "summary_sha256": sha(summary_path), "analysis_proof_sha256": sha(analysis_path),
                 "report_sha256": sha(report)})
    print(report_text(value), flush=True)


def preflight(plan, engine, path):
    fixtures = ("afiro", "sc50b")
    local = dict(plan, preflight_only=True, jobs=[job for job in plan["jobs"]
                 if job["entry"]["repetition"] == 0 and Path(job["entry"]["input"]).stem.lower() in fixtures])
    require(len(local["jobs"]) == 8 and Counter(job["arm"] for job in local["jobs"]) == dict.fromkeys(ARMS, 2),
            "短预检的对照分母不同")
    destination = HERE / "preflight"
    capture(local, engine, path, destination)
    raw = destination / "runs.jsonl"
    standard = engine.p.load_validator(local)
    checker = SimpleNamespace(p=engine.p, expected_child_environment=lambda arm: child_environment(engine, arm))
    verify = prior.scoring.previous.verify_run_row
    with raw.open(encoding="utf-8") as stream:
        rows = [engine.p.benchmark.strict_json(line) for line in stream]
    outcomes = []
    for number, (row, job) in enumerate(zip(rows, local["jobs"], strict=True)):
        verify(row, job, local, number, checker, validator_for(engine.p, standard, job["cold_tie_mode"]))
        value = row["cold_route"] or {}
        volume = row["presolve_marker"] or {}
        oracle = (volume.get("oracle") or {}).get("events")
        presolve, mode = ARMS[job["arm"]]
        expected_route = "reduced" if presolve == "presolve_on" else "original"
        correct_oracle = (isinstance(oracle, list) and len(oracle) == 1 and oracle[0].get("iteration") is None
                          if presolve == "presolve_on" else True)
        outcomes.append({"arm": job["arm"], "input": row["input"], "route": value.get("route"),
                         "quality_pass": row["quality_pass"], "quality_failure": row["quality_failure"],
                         "valid_process": row["valid_process"], "mode": (value.get("zero_tie") or {}).get("mode"),
                         "passed": row["quality_pass"] and row["valid_process"] and value.get("route") == expected_route
                         and cold_tie_valid(value.get("zero_tie"), mode) and correct_oracle})
    passed = all(row["passed"] for row in outcomes)
    save(destination / "proof.json", {"round": 271, "role": "diagnostic_preflight", "passed": passed,
          "scored": False, "plan_sha256": sha(path), "raw_sha256": sha(raw), "outcomes": outcomes})
    require(passed, "真实 CLI 短预检未全部通过")
    print("真实 CLI 短预检 8/8，开预处理均实际约化且保留 null 回调，关闭均走原模型。", flush=True)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("action", choices=("freeze", "check", "preflight", "run", "analyze", "verify"))
    parser.add_argument("--candidate-sha")
    parser.add_argument("--sha")
    args = parser.parse_args()
    path, output = HERE / "unprofiled.json", HERE / "unprofiled-run"
    if args.action == "freeze":
        require(args.candidate_sha and not path.exists(), "需要候选构建散列，冻结计划应为首次写入")
        plan, _ = make_plan(args.candidate_sha)
        save(path, plan)
        print(sha(path), flush=True)
        return
    require(args.sha and sha(path) == args.sha, "冻结计划散列不同")
    plan, engine = make_plan(read(path)["build_proof_sha256"])
    require(engine.identical(read(path), plan), "诊断计划无法重建")
    if args.action == "check":
        print(f"已核对 {len(plan['jobs'])} 条固定单线程诊断任务。", flush=True)
    elif args.action == "preflight":
        preflight(plan, engine, path)
    elif args.action == "run":
        early = read(HERE / "preflight/proof.json")
        require(early["round"] == 271 and early["role"] == "diagnostic_preflight" and early["passed"] is True
                and early["plan_sha256"] == args.sha and early["raw_sha256"] == sha(HERE / "preflight/runs.jsonl"),
                "真实 CLI 短预检与冻结计划不同")
        capture(plan, engine, path, output)
    else:
        analyze(args.action, plan, engine, path, output)


if __name__ == "__main__":
    main()
