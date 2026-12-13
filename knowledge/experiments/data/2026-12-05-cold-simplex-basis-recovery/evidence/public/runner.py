"""第 272 轮冷单纯形重建恢复的三组公开诊断与独立复算。"""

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
PARALLEL_BUILD = ROOT / ".tools/solver-r271-20261205/diagnostic/proof.json"
PINS = {
    ROOT / ".tools/solver-r271-20261205/public/performance.py": "9c5d0614438e3b00ba35ddcb197c60a145dfcb96f4a88cd2a0ab797d54354fb1",
    PRIOR_DRIVER: "7b17483ab9758961aaecd89ebd68064e41e199778539c9734093e55d6fc0b320",
    PRIOR_PLAN: "41a2ef6e597dcb9f320d6e611d97dde559c227d2a24870cd05451be14cf42a0f",
    PRIOR_RAW: "75aadd13d1399afd11f5227fea8e61c3a9dd414db00a1971a9d99ed0cfb5ad7e",
    PRIOR_REPLAY: "573a5405a19f3ccc2b3e9ed056a8cff4b4bf448eea0e287c8acfcde1025140dc",
    PARALLEL_BUILD: "011ba7f687551de0b13b76dff466617144a82d80dd8ef55062fb9c569667b432",
    PRIOR_BUILD: "730e6c42e74c5284b51016820e332a100dc983acc69a96c83453687f8389d250",
}
MODE_ENV = "SOLVER_COLD_REBUILD_RECOVERY"
VERSION = "cold-simplex-r272-diagnostic"
STAGE = "full_lp_diagnostic"
TOKEN = uuid4().hex
ARMS = ("original", "refine", "refactor")
ORDERS = ((0, 1, 2), (2, 1, 0), (1, 2, 0), (0, 2, 1), (2, 0, 1), (1, 0, 2))
COMPARISONS = (("original", "refine"), ("original", "refactor"), ("refine", "refactor"))
RECOVERY_PHASES = ("initial", "zero_cost", "restoring", "restored_objective", "original_objective")
RECOVERY_COUNTS = ("eligible", "primal_only", "dual_only", "both", "attempted", "accepted", "rejected")
RECOVERY_WORK = ("primal_correction_solves", "dual_correction_solves", "same_basis_refactorizations",
                 "trial_failures", "resumed_then_failed")
CHECK_FLAGS = ("valid", "primal_feasible", "basis_dual_feasible", "nonbasic_dual_checked", "nonbasic_dual_feasible")
CHECK_VALUES = ("equation_residual", "bound_violation", "basic_dual_residual", "equation_ratio", "bound_ratio",
                "basic_dual_ratio", "nonbasic_dual_violation", "nonbasic_dual_ratio")


with PRIOR_DRIVER.open("rb") as stream:
    if file_digest(stream, "sha256").hexdigest() != PINS[PRIOR_DRIVER]:
        raise ValueError("第 270 轮冻结驱动身份变化")
spec = spec_from_file_location("r272_r270_frozen", PRIOR_DRIVER)
prior = module_from_spec(spec)
spec.loader.exec_module(prior)
require, read, save, protect, sha = prior.require, prior.read, prior.save, prior.protect, prior.sha


def bind_build(locks, digest, engine):
    directory = ROUND / "diagnostic"
    receipt = protect(locks, directory / "proof.json", digest)
    proof = read(receipt)
    require(proof["round"] == 272 and proof["role"] == "isolated_cold_diagnostic_relink"
            and proof["arm"] == "candidate" and proof["mode"] == "unprofiled" and proof["passed"] is True and proof["timed"] is False
            and proof["formal_sha256"] == engine.CURRENT_SHA
            and proof["formal_graph_sha256"] == prior.scoring.GRAPH_SHA
            and proof["formal_object_sha256"] == prior.scoring.FORMAL_OBJECT_SHA
            and (proof["formal_source_count"], proof["formal_release_count"]) == (159, 5)
            and proof["compile_returncode"] == 0, "诊断构建凭据不同")
    for key in ("exe", "object", "deps", "link_map"):
        require(protect(locks, proof[key], proof[f"{key}_sha256"]).parent == directory, f"构建文件越界 {key}")
    require(Path(proof["exe"]) == directory / "solver-r272.exe", "实际诊断文件名不同")
    require(proof["profile_path"] is None and proof["profile_sha256"] is None
            and not any(flag.startswith(("-fprofile-use", "-fprofile-generate")) for flag in proof["compile_argv"]),
            "同一诊断程序混入了 PGO 配置")
    require(proof["parent_build_proof"] == str(PRIOR_BUILD)
            and proof["parent_build_proof_sha256"] == PINS[PRIOR_BUILD]
            and proof["parallel_build_proof"] == str(PARALLEL_BUILD)
            and proof["parallel_build_proof_sha256"] == PINS[PARALLEL_BUILD]
            and proof["runtime_switch"] == {"name": MODE_ENV, "values": list(ARMS)},
            "父诊断构建或运行时选择凭据不同")
    archive = proof["archive"]
    old_build = read(PRIOR_BUILD)
    source_parent = proof["source_parent"]
    require(source_parent["sha256"] == old_build["candidate_source_sha256"]
            and protect(locks, source_parent["path"], source_parent["sha256"]).is_relative_to(PRIOR),
            "实际诊断源不是从第 270 轮派生")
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
    originals = {(job["entry"]["model_index"], job["entry"]["repetition"]): job
                 for job in old_jobs if job["arm"] == "presolve_on"}
    require(set(originals) == {(model, repeat) for model in range(91) for repeat in range(2)}
            and len(old_jobs) == 2 * len(originals), "既有公开预处理计划的分母不同")
    jobs = []
    for model in range(91):
        for repeat in range(2):
            for position, column in enumerate(ORDERS[(2 * model + repeat) % len(ORDERS)]):
                arm = ARMS[column]
                job = deepcopy(originals[model, repeat])
                require(job["environment"] == {} and job["entry"]["expected_options"]["ipm"]["presolve"] is True,
                        "公开预处理模式或叶环境不同")
                job.update(arm=arm, rebuild_recovery_mode=arm)
                entry = job["entry"]
                entry.update(backend_version=VERSION, position_in_pair=position)
                entry["command"][0] = exe
                jobs.append(job)
    positions = Counter((job["arm"], job["entry"]["position_in_pair"]) for job in jobs)
    pair_orders = Counter()
    for begin in range(0, len(jobs), len(ARMS)):
        order = [job["arm"] for job in jobs[begin:begin + len(ARMS)]]
        pair_orders.update((left, right) for i, left in enumerate(order) for right in order[i + 1:])
    require(len(jobs) == 546 and len(positions) == 9 and Counter(positions.values()) == {60: 4, 61: 4, 62: 1}
            and len(pair_orders) == 6 and set(pair_orders.values()) == {91}, "三组执行位置未配平")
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
    plan.update(round=272, role="diagnostic_only", stage=STAGE, scored=False, preflight_only=False,
                build_proof_sha256=digest, compiler_profile_mode="unprofiled", protected=locks,
                schedule_parent_sha256=PINS[PRIOR_PLAN], prior_raw_sha256=PINS[PRIOR_RAW],
                environment_factor=MODE_ENV, jobs=jobs)
    engine.p.check_protected(plan)
    return plan, engine


def valid_recovery_checks(check, protocol):
    if check is None:
        return True
    return (isinstance(check, dict) and check.keys() == {*CHECK_FLAGS, *CHECK_VALUES}
            and all(type(check[key]) is bool for key in CHECK_FLAGS)
            and all(check[key] is None or protocol.benchmark.finite_real(check[key]) and check[key] >= 0
                    for key in CHECK_VALUES))


def rebuild_recovery_valid(recovery, mode, protocol):
    if (not isinstance(recovery, dict) or recovery.keys() != {
            "mode", "phase", *RECOVERY_WORK, "seconds", "last_phase", "last_original", "last_trial"}
            or mode not in ARMS or recovery["mode"] != mode):
        return False
    phases = recovery["phase"]
    if not isinstance(phases, dict) or phases.keys() != set(RECOVERY_PHASES):
        return False
    for phase in phases.values():
        if not isinstance(phase, dict) or phase.keys() != set(RECOVERY_COUNTS):
            return False
        if not all(type(value) is int and 0 <= value <= prior.MAX_STEPS for value in phase.values()):
            return False
        if not (phase["eligible"] == phase["primal_only"] + phase["dual_only"] + phase["both"]
                and phase["accepted"] + phase["rejected"] <= phase["attempted"] <= phase["eligible"]
                and (mode != "original" or phase["attempted"] == 0)):
            return False
    return (all(type(recovery[key]) is int and 0 <= recovery[key] <= prior.MAX_STEPS for key in RECOVERY_WORK)
            and protocol.benchmark.finite_real(recovery["seconds"]) and recovery["seconds"] >= 0
            and (recovery["last_phase"] is None or recovery["last_phase"] in RECOVERY_PHASES)
            and all(valid_recovery_checks(recovery[key], protocol) for key in ("last_original", "last_trial")))


def validator_for(protocol, standard, mode):
    from_prior = prior.make_cold_validator(protocol, standard)

    def valid_process(row):
        report = row.get("report")
        if not isinstance(report, dict) or row.get("configuration_matches") is not True:
            return False
        if any(row.get(f"{name}_marker_error") is not None for name in ("presolve", "coupled", "energy")):
            return False
        marker = prior.route_marker(row, protocol)
        if marker is None or "phase" not in marker or not rebuild_recovery_valid(marker.get("rebuild_recovery"), mode, protocol):
            return False
        cold = {key: value for key, value in marker.items() if key != "rebuild_recovery"}
        presolve = report["options"]["ipm"]["presolve"]
        if presolve is not True or not prior.phase_marker_valid(cold, report, presolve, protocol):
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
    require(arm in ARMS, "未知重建恢复模式")
    return {**engine.expected_child_environment("candidate"), MODE_ENV: arm}


@contextmanager
def child_launch(engine, job):
    mode = job["rebuild_recovery_mode"]
    command = job["entry"]["command"]
    require(mode == job["arm"] and mode in ARMS, "运行模式与固定臂不同")
    with engine.child_launch(engine.p, command, "candidate", job["environment"]) as baseline:
        invoke = engine.p.subprocess.run
        observed = {}

        def spawn(argv, *args, **kwargs):
            supplied = kwargs.get("env")
            require(not observed and list(argv) == list(command) and isinstance(supplied, dict)
                    and not {MODE_ENV, "SOLVER_COLD_ZERO_TIE"} & {key.upper() for key in supplied}, "实际子进程存在额外模式或不是固定入口")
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
            or name.upper() in ("LLVM_PROFILE_FILE", MODE_ENV, "SOLVER_COLD_ZERO_TIE") for name in os.environ), "已有输出或外部运行开关")
    raw = output / "runs.jsonl"
    plan_hash = sha(path)
    worker = engine.old.imported(engine.WORKER, "r272_frozen_lp_worker")
    standard = engine.p.load_validator(plan)
    validators = {mode: validator_for(engine.p, standard, mode) for mode in ARMS}
    with engine.share().hold_readonly([path, plan[next(iter(ARMS))]]):
        engine.p.check_protected(plan)
        output.mkdir(parents=True, exist_ok=False)
        with raw.open("x", encoding="utf-8", newline="\n") as stream:
            for index, job in enumerate(plan["jobs"]):
                with child_launch(engine, job) as actual:
                    row = worker.execute(job, plan, index, validators[job["rebuild_recovery_mode"]], engine.p)
                row["actual_child_environment"] = actual
                row["cold_route"] = prior.route_marker(row, engine.p)
                stream.write(json.dumps(row, ensure_ascii=False, allow_nan=False) + "\n")
                stream.flush()
                if (index + 1) % 60 == 0 or index + 1 == len(plan["jobs"]):
                    print(f"{index + 1}/{len(plan['jobs'])}", flush=True)
            os.fsync(stream.fileno())
        engine.p.check_protected(plan)
        require(sha(path) == plan_hash, "诊断期间冻结计划变化")
    save(output / "run-proof.json", dict(round=272, role="diagnostic_only", scored=False, stage=STAGE,
         process_token=TOKEN, plan_sha256=plan_hash, raw_sha256=sha(raw), raw_path=str(raw),
         processes=len(plan["jobs"]), environment_factor=MODE_ENV,
         image_sha256={arm: plan[f"{arm}_sha256"] for arm in ARMS}))



def row_details(row):
    report = row["report"] or {}
    marker = row["cold_route"] or {}
    phase = marker.get("phase")
    warm = marker.get("stats")
    warm = warm if isinstance(warm, dict) else {}
    phase_state = ("not_observed" if not isinstance(phase, dict) or phase.keys() != prior.PHASE_FIELDS else
                   "restored" if phase["objective_restored"] else
                   "started_without_restore" if phase["feasibility_started"] else "not_started")
    return {
        "run_index": row["run_index"], "model_index": row["model_index"], "repetition": row["repetition"],
        "input": row["input"], "returncode": row["returncode"], "process_error": row["error"],
        "diagnostic_process_valid": row["valid_process"], "classification": row["classification"],
        "status": row["status"], "quality_pass": row["quality_pass"], "quality_failure": row["quality_failure"],
        "route": marker.get("route"), "warm_status": marker.get("warm_status"), "warm_stage": warm.get("stage"),
        "local_accepted": marker.get("local_accepted"), "simplex_iterations": report.get("simplex_iterations"),
        "message": report.get("message"), "phase": phase, "phase_state": phase_state, "recovery": marker.get("rebuild_recovery"),
        "warm": {name: warm.get(name) for name in ("steps_started", "steps_completed", "dual_steps_completed",
                 "last_pivot", "ftran", "update", "pricing_seconds", "rebuild_seconds", "total_seconds")},
        "timings": report.get("timings"), "wall_budget_exceeded": row["wall_budget_exceeded"],
        "numerical_budget_exceeded": row["numerical_budget_exceeded"],
        "penalized_wall_seconds": row["quality_penalized_wall_seconds"],
        "penalized_numerical_seconds": row["quality_penalized_numerical_seconds"],
    }


def summarize_arm(rows, plan, engine):
    details = [row_details(row) for row in rows]
    phase_counts, recovery_counts, recovery_models = Counter(), Counter(), {}
    phase_outcomes = Counter()
    recovery_phases = {phase: Counter(dict.fromkeys(RECOVERY_COUNTS, 0)) for phase in RECOVERY_PHASES}
    recovery_outcomes = Counter()
    recovery_seconds = []
    for row in details:
        valid, phase, recovery = (row[key] for key in ("diagnostic_process_valid", "phase", "recovery"))
        phase_outcomes[f"{row['phase_state']}/{'pass' if row['quality_pass'] else 'fail'}"] += 1
        if valid and isinstance(phase, dict):
            phase_counts.update(dict(records=1, feasibility_started=phase["feasibility_started"],
                                     feasibility_steps=phase["feasibility_steps"], objective_restored=phase["objective_restored"],
                                     restored_and_quality=phase["objective_restored"] and row["quality_pass"]))
        if valid and isinstance(recovery, dict):
            recovery_counts["records"] += 1
            recovery_seconds.append(recovery["seconds"])
            for key in RECOVERY_WORK:
                recovery_counts[key] += recovery[key]
                if recovery[key]:
                    recovery_models.setdefault(key, set()).add(row["model_index"])
            for phase, ledger in recovery["phase"].items():
                recovery_phases[phase].update(ledger)
            for key in RECOVERY_COUNTS:
                count = sum(ledger[key] for ledger in recovery["phase"].values())
                recovery_counts[key] += count
                if count:
                    recovery_models.setdefault(key, set()).add(row["model_index"])
            attempted = any(ledger["attempted"] for ledger in recovery["phase"].values())
            accepted = any(ledger["accepted"] for ledger in recovery["phase"].values())
            recovery_state = "accepted" if accepted else "attempted" if attempted else "not_attempted"
            recovery_outcomes[f"{recovery_state}/{'pass' if row['quality_pass'] else 'fail'}"] += 1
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
        "recovery_counts": dict(recovery_counts), "recovery_clock_seconds_sum": sum(recovery_seconds),
        "recovery_phases": {phase: dict(ledger) for phase, ledger in recovery_phases.items()},
        "recovery_outcomes": dict(recovery_outcomes),
        "recovery_models": {key: len(models) for key, models in recovery_models.items()},
        "rows": details,
    }
    for metric, field in prior.scoring.scoring.METRICS.items():
        result[f"{metric}_sgm10_seconds"] = engine.p.compare_lp.shifted_geometric_mean([row[field] for row in rows])
    return result


def compare_pair(before, after):
    return {"model_index": before["model_index"], "repetition": before["repetition"], "input": before["input"],
            "outcome": f"{'pass' if before['quality_pass'] else 'fail'}/{'pass' if after['quality_pass'] else 'fail'}",
            "before": before["run_index"], "after": after["run_index"],
            "status_before": before["status"], "status_after": after["status"],
            "phase_before": before["phase_state"], "phase_after": after["phase_state"],
            "stage_before": before["warm_stage"], "stage_after": after["warm_stage"],
            "steps_before": before["simplex_iterations"], "steps_after": after["simplex_iterations"],
            "recovery_before": before["recovery"], "recovery_after": after["recovery"]}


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
        marker = remove_clocks({key: item for key, item in marker.items() if key != "rebuild_recovery"})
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


def historical_original(keyed, protocol, models, repeats):
    with PRIOR_RAW.open(encoding="utf-8") as stream:
        records = [protocol.benchmark.strict_json(line) for line in stream]
    old = {(row["model_index"], row["repetition"]): row for row in records if row["arm"] == "presolve_on"}
    require(len(records) == 2 * len(old) and set(old) == {(i, j) for i in models for j in repeats},
            "历史开启预处理的运行分母不同")
    cases = []
    for i in models:
        for j in repeats:
            before, current = old[i, j], keyed["original", i, j]
            require(before["input"] == current["input"] and before["model_sha256"] == current["model_sha256"],
                    "历史原模式模型不同")
            paths = differences(comparable(before), comparable(current), protocol)
            before_count = (before["report"] or {}).get("simplex_iterations")
            after_count = (current["report"] or {}).get("simplex_iterations")
            budget = any(row["status"] == "time_limit" or row["wall_budget_exceeded"] or row["numerical_budget_exceeded"]
                         for row in (before, current))
            cases.append({"input": current["input"], "model_index": i, "repetition": j,
                          "prior_run_index": before["run_index"], "original_run_index": current["run_index"],
                          "differences": paths, "status_prior": before["status"], "status_original": current["status"],
                          "steps_prior": before_count, "steps_original": after_count,
                          "budget_edge_with_different_paid_steps": bool(paths and budget and before_count != after_count)})
    return {"runs": len(cases), "identical": sum(not case["differences"] for case in cases),
            "budget_edge_with_different_paid_steps": sum(case["budget_edge_with_different_paid_steps"] for case in cases),
            "cases": cases}


def summarize(rows, plan, engine):
    standard = engine.p.load_validator(plan)
    validators = {mode: validator_for(engine.p, standard, mode) for mode in ARMS}
    checker = SimpleNamespace(p=engine.p, expected_child_environment=lambda arm: child_environment(engine, arm))
    verify = prior.scoring.previous.verify_run_row
    keyed = {}
    for index, (row, job) in enumerate(zip(rows, plan["jobs"], strict=True)):
        key = verify(row, job, plan, index, checker, validators[job["rebuild_recovery_mode"]])
        require(key not in keyed and engine.p.typed_equal(row["cold_route"], prior.route_marker(row, engine.p)),
                "重复原始记录或冷入口凭据不同")
        keyed[key] = row
    models, repeats = range(plan["model_count"]), range(plan["repeats"])
    require(set(keyed) == {(arm, i, j) for arm in ARMS for i in models for j in repeats}, "四组诊断分母不同")
    arms = {arm: summarize_arm([keyed[arm, i, j] for i in models for j in repeats], plan, engine) for arm in ARMS}
    by_index = {arm: {(row["model_index"], row["repetition"]): row for row in stats["rows"]}
                for arm, stats in arms.items()}
    pairs = {}
    for first, second in COMPARISONS:
        cases = []
        for i in models:
            for j in repeats:
                before, after = (by_index[arm][i, j] for arm in (first, second))
                require(before["input"] == after["input"], "组内配对模型不同")
                cases.append(compare_pair(before, after))
        pairs[f"{first}_to_{second}"] = {
            "outcomes_before_then_after": dict(Counter(row["outcome"] for row in cases)),
            "wall_sgm10_seconds_delta": arms[second]["wall_sgm10_seconds"] - arms[first]["wall_sgm10_seconds"],
            "numerical_sgm10_seconds_delta": arms[second]["numerical_sgm10_seconds"] - arms[first]["numerical_sgm10_seconds"],
            "cases": cases,
        }
    return {"round": 272, "role": "diagnostic_only", "scored": False, "stage": STAGE,
            "processes": len(rows), "model_count": plan["model_count"], "repeats": plan["repeats"],
            "threads": plan["threads"], "wall_penalty_seconds": plan["wall_timeout"],
            "numerical_penalty_seconds": plan["time_limit"], "sgm_shift_seconds": plan["sgm_shift"],
            "compiler_profile_mode": plan["compiler_profile_mode"], "arms": arms, "pairs": pairs,
            "historical_original_non_timing": historical_original(keyed, engine.p, models, repeats),
            "historical_plan_sha256": plan["schedule_parent_sha256"], "historical_raw_sha256": plan["prior_raw_sha256"],
            "default_adopted": False, "final_stage_parity": False}


def report_text(result):
    lines = ["# 第 272 轮冷单纯形重建恢复诊断", "",
             "同一隔离 C++ 程序开启公共预处理，在 91 个公开 LP 上单线程运行，每组每题两次，合计 546 次。"
             "原模型质量、5 秒数值预算与 35 秒墙钟限制相同。全部失败计入惩罚。"
             "耗时 SGM10 的平移量为 10 秒。", "",
             "| 模式 | 原模型达标 | 数值错误 | 未解决 | 超时 | 恢复尝试 | 恢复获准 | 墙钟 SGM10（毫秒） | 数值 SGM10（毫秒） |",
             "| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |"]
    labels = {"original": "原路径", "refine": "重建时校正", "refactor": "重建时重新分解"}
    for arm, stats in result["arms"].items():
        statuses = stats["statuses"]
        recoveries = stats["recovery_counts"]
        lines.append(f"| {labels[arm]} | {stats['quality']}/{stats['runs']} | "
                     f"{statuses.get('numerical_error', 0)} | {statuses.get('unresolved', 0)} | {statuses.get('time_limit', 0)} | "
                     f"{recoveries.get('attempted', 0)} | {recoveries.get('accepted', 0)} | "
                     f"{1000*stats['wall_sgm10_seconds']:.3f} | {1000*stats['numerical_sgm10_seconds']:.3f} |")
    lines.extend(["", "| 对照方向 | 两组均达标 | 仅第一组达标 | 仅第二组达标 | 均未达标 |",
                  "| --- | ---: | ---: | ---: | ---: |"])
    for name, pairs in result["pairs"].items():
        first, second = name.split("_to_")
        counts = pairs["outcomes_before_then_after"]
        count_text = " | ".join(str(counts.get(key, 0)) for key in ("pass/pass", "pass/fail", "fail/pass", "fail/fail"))
        lines.append(f"| {labels[first]} → {labels[second]} | {count_text} |")
    history = result["historical_original_non_timing"]
    lines.extend(["", f"与第 270 轮开启预处理配对后，原路径非计时结果完全一致 {history['identical']}/{history['runs']} 次。"
                  f"预算边缘且已完成迭代数有变化的对照为 {history['budget_edge_with_different_paid_steps']} 次。"
                  "恢复、失败阶段及逐次差异见 summary.json。正式公开 LP 排名沿用第 269 轮对照。"])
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
        require(first["round"] == 272 and first["role"] == "diagnostic_only" and first["scored"] is False
                and first["stage"] == STAGE and first["process_token"] != TOKEN and first["plan_sha256"] == plan_hash
                and first["raw_sha256"] == raw_hash and first["raw_path"] == str(raw)
                and first["environment_factor"] == MODE_ENV and first["processes"] == len(plan["jobs"])
                and first["image_sha256"] == {arm: plan[f"{arm}_sha256"] for arm in ARMS}, "捕获凭据与原件不同")
        with raw.open(encoding="utf-8") as stream:
            rows = [engine.p.benchmark.strict_json(line) for line in stream]
        value = summarize(rows, plan, engine)
        value.update(plan_sha256=plan_hash, raw_sha256=raw_hash)
        receipt = dict(round=272, role="diagnostic_only", scored=False, process_token=TOKEN,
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
    require(len(local["jobs"]) == 6 and Counter(job["arm"] for job in local["jobs"]) == dict.fromkeys(ARMS, 2),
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
        verify(row, job, local, number, checker, validator_for(engine.p, standard, job["rebuild_recovery_mode"]))
        value = row["cold_route"] or {}
        volume = row["presolve_marker"] or {}
        oracle = (volume.get("oracle") or {}).get("events")
        mode = job["arm"]
        correct_oracle = isinstance(oracle, list) and len(oracle) == 1 and oracle[0].get("iteration") is None
        outcomes.append({"arm": job["arm"], "input": row["input"], "route": value.get("route"),
                         "quality_pass": row["quality_pass"], "quality_failure": row["quality_failure"],
                         "valid_process": row["valid_process"], "mode": (value.get("rebuild_recovery") or {}).get("mode"),
                         "passed": row["quality_pass"] and row["valid_process"] and value.get("route") == "reduced"
                         and rebuild_recovery_valid(value.get("rebuild_recovery"), mode, engine.p) and correct_oracle})
    passed = all(row["passed"] for row in outcomes)
    save(destination / "proof.json", {"round": 272, "role": "diagnostic_preflight", "passed": passed,
          "scored": False, "plan_sha256": sha(path), "raw_sha256": sha(raw), "outcomes": outcomes})
    require(passed, "真实 CLI 短预检未全部通过")
    print("真实 CLI 短预检 6/6，三种模式均实际约化、保留 null 回调并通过原模型质量检查。", flush=True)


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
        require(early["round"] == 272 and early["role"] == "diagnostic_preflight" and early["passed"] is True
                and early["plan_sha256"] == args.sha and early["raw_sha256"] == sha(HERE / "preflight/runs.jsonl"),
                "真实 CLI 短预检与冻结计划不同")
        capture(plan, engine, path, output)
    else:
        analyze(args.action, plan, engine, path, output)


if __name__ == "__main__":
    main()
