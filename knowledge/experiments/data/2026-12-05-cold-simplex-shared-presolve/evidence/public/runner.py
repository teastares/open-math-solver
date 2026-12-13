"""第 270 轮公共预处理后冷单纯形的独立诊断，不用于发布评分。"""

import argparse
from collections import Counter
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
EXPERIMENT = HERE.parent
ROOT = HERE.parents[2]
PRIOR = ROOT / ".tools/solver-r269-20261205/public"
REPLAY = PRIOR / "fresh-use-run/replay-proof.json"
PINS = {
    PRIOR / "performance.py": "9cf34994788d3183591c1cd0f565fde36c9fd9f565294780baf924fb0a89b91d",
    PRIOR / "fresh-use.json": "72200d90f8499143385015405fb77a342151d93ec7f5945c7cbd237b34647871",
    REPLAY: "d230acfec3ad94eb9b109ade83ff9af368cbc058c30576647447342f904d153d",
}
REFERENCE = PRIOR / "fresh-use-run/summary.json"
PINS[REFERENCE] = "867e5c1930aa125c12dc6fb095972f96a9636df6ca609f08d1670cfbcaf013db"
ORIGINAL_ARMS = ("baseline", "stock", "candidate", "highs")
ARMS = ("presolve_on", "presolve_off")
COLD_VERSION = "cold-simplex-r270-diagnostic"
MAX_STEPS = 2**63 - 1
COLD_ROUTES = ("original", "reduced", "empty", "none")
COLD_FIELDS = {"schema", "route", "warm_status", "local_accepted", "rows", "cols", "nonzeros", "step_limit", "stats"}
PHASE_FIELDS = {"feasibility_started", "feasibility_steps", "objective_restored"}
COLD_PREFIX = "R270_COLD "
STAGE = "full_lp_diagnostic"
TOKEN = uuid4().hex
FAILURE_CODES = {"unresolved": (4, "incomplete"), "error": (2, "solver_error")}


def sha(path):
    with Path(path).open("rb") as stream:
        return file_digest(stream, "sha256").hexdigest()


driver = PRIOR / "performance.py"
if sha(driver) != PINS[driver]:
    raise ValueError("第 269 轮冻结协议驱动身份发生变化")
spec = spec_from_file_location("r270_matched_protocol", driver)
previous = module_from_spec(spec)
spec.loader.exec_module(previous)
require, read, save, protect = previous.require, previous.read, previous.save, previous.protect
scoring = previous.previous


def bind_build(locks, mode, arm, digest, engine):
    directory = EXPERIMENT / f"{'fresh' if mode == 'fresh-use' else mode}-{arm}"
    proof_path = protect(locks, directory / "proof.json", digest)
    proof = read(proof_path)
    require(proof["round"] == 270 and proof["role"] == "isolated_ipm_relink"
            and proof["arm"] == arm and proof["mode"] == mode and proof["passed"] is True
            and proof["timed"] is False and proof["compile_returncode"] == 0
            and proof["formal_sha256"] == engine.CURRENT_SHA
            and proof["formal_graph_sha256"] == scoring.GRAPH_SHA
            and proof["formal_object_sha256"] == scoring.FORMAL_OBJECT_SHA
            and (proof["formal_source_count"], proof["formal_release_count"]) == (159, 5),
            f"未通过隔离正式构建验证 {proof_path}")
    for key in ("exe", "object", "deps", "link_map"):
        require(protect(locks, proof[key], proof[f"{key}_sha256"]).parent == directory,
                f"构建原件超出隔离目录 {key}")
    require(Path(proof["exe"]) == directory / "solver-r270.exe", "候选程序实际文件不同")
    protect(locks, directory / "compile.log", proof["compile_log_sha256"])
    archive = proof["archive"]
    require(archive["members"] == ["ipm.cpp.obj", "regularized_ldl.cpp.obj"]
            and protect(locks, archive["path"], archive["sha256"]).parent == directory,
            "候选 IPM 库构造范围不同")
    for path, expected in proof["locked_inputs"].items():
        protect(locks, path, expected)
    for path, expected in proof["original_simplex"].items():
        protect(locks, path, expected)
    argv = proof["compile_argv"]
    profiles = [flag.split("=", 1)[1] for flag in argv if flag.startswith("-fprofile-use=")]
    if mode == "unprofiled":
        require(arm == "candidate" and not profiles and not any(flag.startswith("-fprofile-generate") for flag in argv)
                and proof["profile_path"] is None and proof["profile_sha256"] is None,
                "无 PGO 诊断对象混入训练配置")
    else:
        require(len(profiles) == 1, "实际编译必须消费一个 PGO 配置")
        if mode == "fresh-use":
            profile = protect(locks, proof["profile_path"], proof["profile_sha256"])
            require(Path(profiles[0]).resolve() == profile, "实际编译未绑定新训练计数")
        else:
            protect(locks, profiles[0])
            if arm == "stock":
                require(proof["normalized_stock_match"] is True, "严格模式原版未复现正式映像")
    if arm == "candidate":
        require(argv.count("-ivfsoverlay") == 1, "候选未使用唯一源码覆盖")
        overlay = protect(locks, argv[argv.index("-ivfsoverlay") + 1], proof["overlay_sha256"])
        roots = read(overlay)["roots"]
        require(len(roots) == 1 and Path(roots[0]["name"]).resolve() == ROOT / "src/ipm.cpp",
                "冷启动候选覆盖了公共 IPM 入口以外的源文件")
        candidate_source = protect(locks, roots[0]["external-contents"], proof["candidate_source_sha256"])
        require(candidate_source.is_relative_to(EXPERIMENT), "隔离源码不在本轮目录")
    else:
        require("-ivfsoverlay" not in argv and proof["candidate_source_sha256"] is None,
                "对照混入冷启动候选源")
    return proof


def make_plan(mode, digests):
    base, engine, _, _, locks = scoring.previous.sibling.base.context()
    for path, expected in PINS.items():
        protect(locks, path, expected)
    protect(locks, Path(__file__))
    parent, replay = read(PRIOR / "fresh-use.json"), read(REPLAY)
    require(parent["round"] == replay["round"] == 269 and replay["fully_identical"] is True
            and PINS[PRIOR / "fresh-use.json"] == replay["plan_sha256"]
            and parent["baseline"] == base["baseline"] == str(engine.BASELINE)
            and parent["highs"] == base["highs"] == str(engine.HIGH)
            and parent["baseline_sha256"] == engine.CURRENT_SHA and parent["highs_sha256"] == engine.HIGH_SHA
            and parent["current_host_identity_sha256"] == base["current_host_identity_sha256"]
            and all(parent[key] == value for key, value in engine.RESOURCES.items()),
            "既有单线程公开计划不同")
    require(engine.identical(scoring.schedule(base["jobs"], {arm: parent[arm] for arm in ORIGINAL_ARMS}), parent["jobs"]),
            "旧计划的固定模型、命令或配对顺序不同")
    stock_mode = "strict" if mode == "unprofiled" else mode
    stock = bind_build(locks, stock_mode, "stock", digests["stock"], engine)
    candidate = bind_build(locks, mode, "candidate", digests["candidate"], engine)
    require(stock["formal_compile_argv"] == candidate["formal_compile_argv"]
            and stock["original_simplex"] == candidate["original_simplex"]
            and stock["archive"]["unchanged_member_sha256"] == candidate["archive"]["unchanged_member_sha256"]
            and stock["exe_sha256"] != candidate["exe_sha256"] and bool(stock["original_simplex"]),
            "原单纯形对象身份、公共 IPM 编译或匹配构建不同")
    if mode == "fresh-use":
        note = read(protect(locks, EXPERIMENT / "matched-build-proof.json", digests["matched"]))
        require(note["round"] == 270 and note["passed"] is True
                and note["refreshed_stock_matches_formal_pe_normalized"] is True
                and note["official_sha256"] == engine.CURRENT_SHA, "匹配重训凭据不同")
        for arm, proof in (("stock", stock), ("candidate", candidate)):
            record = note["builds"][arm]
            require(record["sha256"] == digests[arm] and record["exe_sha256"] == proof["exe_sha256"]
                    and record["exe"] == proof["exe"], f"匹配重训和实际程序身份不同 {arm}")
            training = note["training_proofs"][arm]
            protect(locks, training["path"], training["sha256"])
    plan = {key: parent[key] for key in (*engine.RESOURCES, "repo", "validation_protocol",
                                            "current_host_identity_sha256")}
    protect(locks, parent["baseline"], engine.CURRENT_SHA)
    protect(locks, parent["highs"], engine.HIGH_SHA)
    for arm in ARMS:
        plan.update({arm: candidate["exe"], f"{arm}_sha256": candidate["exe_sha256"]})
    reference = read(REFERENCE)
    require(reference["round"] == 269 and reference["plan_sha256"] == replay["plan_sha256"]
            and reference["raw_sha256"] == replay["raw_sha256"]
            and replay["summary_sha256"] == PINS[REFERENCE], "历史正式及 HiGHS 引用身份不同")
    models = sorted((j for j in parent["jobs"] if j["arm"] == "baseline"),
                    key=lambda job: (job["entry"]["model_index"], job["entry"]["repetition"]))
    jobs = []
    for previous_job in models:
        old = previous_job["entry"]
        order = ARMS if (old["model_index"] + old["repetition"]) % 2 == 0 else ARMS[::-1]
        for position, arm in enumerate(order):
            job = deepcopy(previous_job)
            job["arm"] = arm
            entry = job["entry"]
            command = entry["command"]
            flag = command.index("--ipm-presolve")
            require(command[flag + 1] == "on" and entry["expected_options"]["ipm"]["presolve"] is True,
                    "原固定公开入口不再启用公共预处理")
            command[0] = candidate["exe"]
            command[flag + 1] = "on" if arm == "presolve_on" else "off"
            entry["expected_options"]["ipm"]["presolve"] = arm == "presolve_on"
            entry["backend_version"] = COLD_VERSION
            entry["position_in_pair"] = position
            jobs.append(job)
    plan.update(round=270, role="diagnostic_only", stage=STAGE, scored=False, preflight_only=False,
                build_proof_sha256=digests, compiler_profile_mode=mode, protected=locks,
                prior_release_result_sha256=PINS[REFERENCE], schedule_parent_sha256=replay["plan_sha256"], jobs=jobs)
    require(len(jobs) == 364 and len(models) == 182 and Counter(j["arm"] for j in jobs) == dict.fromkeys(ARMS, 182),
            "诊断双臂分母不同")
    for job in jobs:
        engine.p.check_command(job["entry"])
    require(Counter((job["arm"], job["entry"]["position_in_pair"]) for job in jobs)
            == {(arm, position): 91 for arm in ARMS for position in (0, 1)},
            "双臂在每个位置的运行数未配平")
    engine.p.check_protected(plan)
    return plan, engine


def route_marker(row, protocol):
    lines = [line for line in row["stderr"].splitlines() if line.startswith(COLD_PREFIX)]
    if len(lines) != 1:
        return None
    try:
        value = protocol.benchmark.strict_json(lines[0][len(COLD_PREFIX):])
    except (TypeError, ValueError):
        return None
    return value if isinstance(value, dict) else None


def valid_trial_phase(phase, steps, accepted):
    if phase is None:
        return True
    if not isinstance(phase, dict) or set(phase) != PHASE_FIELDS:
        return False
    started, completed, restored = (phase[name] for name in
        ("feasibility_started", "feasibility_steps", "objective_restored"))
    if type(started) is not bool or type(restored) is not bool or type(completed) is not int:
        return False
    return (0 <= completed <= (steps or 0)
            and (started or (completed == 0 and not restored))
            and (not accepted or not started or restored))


def phase_marker_valid(marker, report, presolve, protocol):
    if not isinstance(marker, dict) or set(marker) - {"phase"} != COLD_FIELDS:
        return False
    route = marker["route"]
    if type(marker["schema"]) is not int or marker["schema"] != 1 or route not in COLD_ROUTES:
        return False
    if type(marker["local_accepted"]) is not bool or type(marker["step_limit"]) is not int or marker["step_limit"] != MAX_STEPS:
        return False
    if not presolve and route not in ("original", "none"):
        return False
    warm = marker["stats"]
    status = marker["warm_status"]
    steps = report.get("simplex_iterations")
    if steps is not None and (type(steps) is not int or not 0 <= steps <= MAX_STEPS):
        return False
    phase = marker.get("phase")
    if not valid_trial_phase(phase, steps, marker["local_accepted"]):
        return False
    if warm is None and phase is not None and phase["feasibility_started"]:
        return False
    dims = [marker[key] for key in ("rows", "cols", "nonzeros")]
    if route in ("empty", "none"):
        return warm is None and status is None and not marker["local_accepted"] and steps in (None, 0) and all(
            value is None or type(value) is int and value >= 0 for value in dims)
    if not all(type(value) is int and value >= 0 for value in dims):
        return False
    if warm is None:
        early = {None: "error", "time_limit": "time_limit", "numerical_error": "numerical_error",
                 "exception": "error"}
        return (phase is None and status in early and not marker["local_accepted"] and steps in (None, 0)
                and report.get("status") in (early[status], "time_limit"))
    if not isinstance(warm, dict) or not isinstance(status, str):
        return False
    if marker["local_accepted"] and status != "accepted":
        return False
    if status == "accepted" and not marker["local_accepted"] and report.get("status") not in (
            "time_limit", "verification_failed", "error"):
        return False
    counts = [warm.get(key) for key in ("steps_completed", "pivots", "bound_flips", "steps_started",
              "dual_steps_completed", "dual_pivots", "dual_steps_started")]
    if not all(type(value) is int and 0 <= value <= MAX_STEPS for value in counts):
        return False
    completed, pivots, flips, started, dual_completed, dual_pivots, dual_started = counts
    if not 0 <= completed <= pivots + flips <= started <= MAX_STEPS or steps != completed:
        return False
    if not 0 <= dual_completed <= dual_pivots <= dual_started <= started:
        return False
    if status == "accepted" and warm.get("dual_entered") is True:
        entry, last = warm.get("dual_entry_checks"), warm.get("last_checks")
        if not isinstance(entry, dict) or not all(entry.get(field) is True for field in (
                "basis_dual_feasible", "nonbasic_dual_checked", "nonbasic_dual_feasible")):
            return False
        if not isinstance(last, dict) or not all(last.get(field) is True for field in (
                "valid", "primal_feasible", "basis_dual_feasible")):
            return False
        certified_dual = all(last.get(field) is True for field in ("nonbasic_dual_checked", "nonbasic_dual_feasible"))
        restored_primal = (phase is not None and phase["objective_restored"]
                           and all(last.get(field) is False for field in ("nonbasic_dual_checked", "nonbasic_dual_feasible")))
        if not (certified_dual or restored_primal) or warm.get("dual_checks_started") != warm.get("dual_checks_completed"):
            return False
    for key in ("init", "factor", "solve_n", "solve_t", "ftran", "btran", "update"):
        record = warm.get(key)
        if not isinstance(record, dict) or not all(type(record.get(field)) is int for field in ("started", "completed")):
            return False
        if not 0 <= record["started"] - record["completed"] <= 1:
            return False
        seconds = record.get("seconds")
        if not protocol.benchmark.finite_real(seconds) or seconds < 0:
            return False
    return True


def legacy_process_valid(standard, row):
    old = dict(row)
    fields = ("presolve_marker", "presolve_marker_error", "coupled_marker", "coupled_marker_error",
              "energy_marker", "energy_marker_error")
    old.update(zip(fields, standard.inspect_markers(row["stderr"], "diagnostic_on"), strict=True))
    return bool(standard.valid_process(old))


def make_cold_validator(protocol, standard):
    def inspect_markers(stderr, variant):
        primary, error, coupled, coupled_error, energy, energy_error = standard.inspect_markers(stderr, variant)
        if isinstance(primary, dict) and primary.get("enabled") is False:
            error = None if standard.valid_marker(primary, False) else "invalid_cold_disabled_marker"
        if isinstance(primary, dict) and primary.get("route") == "reduced":
            # The cold core has no HSD iteration. Reuse other structural checks on
            # a detached proxy for the one allowed terminal callback. Keep the
            # actual null slot and all numeric results in the original and raw rows.
            events = (primary.get("oracle") or {}).get("events")
            if not isinstance(events, list) or len(events) > 1 or any(
                    not isinstance(item, dict) or "iteration" not in item or item["iteration"] is not None
                    for item in events):
                error = "invalid_cold_oracle_callback"
            else:
                proxy = deepcopy(primary)
                if events:
                    proxy["oracle"]["events"][0]["iteration"] = 0
                error = None if standard.valid_marker(proxy, True) else "invalid_cold_reduced_marker"
        return primary, error, coupled, coupled_error, energy, energy_error

    def valid_process(row):
        report = row.get("report")
        if not isinstance(report, dict) or row.get("configuration_matches") is not True:
            return False
        if any(row.get(f"{name}_marker_error") is not None for name in ("presolve", "coupled", "energy")):
            return False
        presolve = report["options"]["ipm"]["presolve"]
        marker = route_marker(row, protocol)
        if not phase_marker_valid(marker, report, presolve, protocol):
            return False
        primary = row.get("presolve_marker") or {}
        if primary.get("enabled") is not presolve:
            return False
        if presolve and primary.get("route") in ("original", "reduced", "empty") and marker["route"] != primary["route"]:
            return False
        if type(report.get("schema_version")) is not int or report["schema_version"] != 1:
            return False
        if report.get("backend") != "ipm" or report.get("backend_version") != COLD_VERSION:
            return False
        if any(key.startswith("ipm_") and value not in (None, 0) for key, value in report.items()):
            return False
        if standard.valid_process(row):
            return True
        # A truthful cold failure can be absent from the legacy IPM process whitelist.
        # The same quality classifier and full failure penalties still apply.
        status = report.get("status")
        if status not in FAILURE_CODES or (row.get("returncode"), row.get("classification")) != FAILURE_CODES[status]:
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
    return SimpleNamespace(inspect_markers=inspect_markers, valid_process=valid_process)


def capture(plan, engine, path, output):
    require(not output.exists() and not any(
            name.upper().startswith(("SOLVER_NORMAL_", "SOLVER_AAT_UPDATE_OBSERVATION_", "SOLVER_R", "SOLVER_V"))
            or name.upper() == "LLVM_PROFILE_FILE" for name in os.environ), "已有诊断目录或额外运行开关")
    raw = output / "runs.jsonl"
    plan_hash = sha(path)
    worker = engine.old.imported(engine.WORKER, "r270_frozen_lp_worker")
    standard = engine.p.load_validator(plan)
    diagnostic = make_cold_validator(engine.p, standard)
    with engine.share().hold_readonly([path, plan[ARMS[0]]]):
        engine.p.check_protected(plan)
        output.mkdir(parents=True, exist_ok=False)
        with raw.open("x", encoding="utf-8", newline="\n") as stream:
            for index, job in enumerate(plan["jobs"]):
                with engine.child_launch(engine.p, job["entry"]["command"], "candidate", job["environment"]) as actual:
                    row = worker.execute(job, plan, index, diagnostic, engine.p)
                row["actual_child_environment"] = actual
                row["cold_route"] = route_marker(row, engine.p)
                row["legacy_process_valid"] = legacy_process_valid(standard, row)
                stream.write(json.dumps(row, ensure_ascii=False, allow_nan=False) + "\n")
                stream.flush()
                if (index + 1) % 60 == 0 or index + 1 == len(plan["jobs"]):
                    print(f"{index + 1}/{len(plan['jobs'])}", flush=True)
            os.fsync(stream.fileno())
        engine.p.check_protected(plan)
        require(sha(path) == plan_hash, "诊断期间冻结计划变化")
    save(output / "run-proof.json", {
        "round": 270, "role": "diagnostic_only", "scored": False, "stage": STAGE, "process_token": TOKEN,
        "plan_sha256": plan_hash, "raw_sha256": sha(raw), "raw_path": str(raw), "processes": len(plan["jobs"]),
        "image_sha256": {arm: plan[f"{arm}_sha256"] for arm in ARMS},
    })


def summarize(rows, plan, engine):
    standard = engine.p.load_validator(plan)
    diagnostic = make_cold_validator(engine.p, standard)
    checker = SimpleNamespace(p=engine.p,
        expected_child_environment=lambda arm: engine.expected_child_environment("candidate"))
    verify = scoring.previous.verify_run_row
    keyed = {}
    for index, (row, job) in enumerate(zip(rows, plan["jobs"], strict=True)):
        key = verify(row, job, plan, index, checker, diagnostic)
        require(key not in keyed and engine.p.typed_equal(row["cold_route"], route_marker(row, engine.p))
                and row["legacy_process_valid"] is legacy_process_valid(standard, row), "重复原件或路由凭据不同")
        keyed[key] = row
    models = range(plan["model_count"])
    repeats = range(plan["repeats"])
    require(set(keyed) == {(arm, i, j) for arm in ARMS for i in models for j in repeats}, "诊断分母不同")
    arms = {}
    for arm in ARMS:
        group = [keyed[arm, i, j] for i in models for j in repeats]
        stats = {
            "runs": len(group), "quality": sum(row["quality_pass"] for row in group),
            "valid_diagnostic_processes": sum(row["valid_process"] for row in group),
            "valid_legacy_processes": sum(row["legacy_process_valid"] for row in group),
            "all_repeats_pass_models": sum(all(keyed[arm, i, j]["quality_pass"] for j in repeats) for i in models),
            "both_repeats_fail_models": sum(not any(keyed[arm, i, j]["quality_pass"] for j in repeats) for i in models),
        }
        statuses, classifications, failures, route_quality, warm_statuses, phase_outcomes = (
            Counter() for _ in range(6))
        phase_counts = Counter()
        details = []
        for row in group:
            report = row["report"] or {}
            marker = row["cold_route"] or {}
            route = marker.get("route", "missing")
            warm = marker.get("warm_status")
            phase = marker.get("phase")
            telemetry = isinstance(phase, dict) and row["valid_process"]
            if telemetry:
                phase_counts["records"] += 1
                phase_counts["feasibility_started"] += phase["feasibility_started"]
                phase_counts["steps"] += phase["feasibility_steps"]
                phase_counts["objective_restored"] += phase["objective_restored"]
                phase_counts["restored_and_original_quality_pass"] += (
                    phase["objective_restored"] and row["quality_pass"])
                phase_state = ("restored" if phase["objective_restored"] else
                               "started_without_restore" if phase["feasibility_started"] else "not_started")
            else:
                phase_state = "not_observed"
            phase_outcomes[f"{phase_state}/{'pass' if row['quality_pass'] else 'fail'}"] += 1
            statuses[row["status"] or "no_report"] += 1
            classifications[row["classification"]] += 1
            route_quality[f"{route}/{'pass' if row['quality_pass'] else 'fail'}"] += 1
            warm_statuses[warm or "no_cold_core"] += 1
            if not row["quality_pass"]:
                failures[row["quality_failure"]] += 1
            details.append({
                "run_index": row["run_index"], "model_index": row["model_index"], "repetition": row["repetition"],
                "input": row["input"], "returncode": row["returncode"], "status": row["status"],
                "raw_classification": row["classification"], "quality_pass": row["quality_pass"],
                "quality_failure": row["quality_failure"], "legacy_process_valid": row["legacy_process_valid"],
                "diagnostic_process_valid": row["valid_process"], "cold_route": route, "warm_status": warm,
                "local_accepted": marker.get("local_accepted"), "simplex_iterations": report.get("simplex_iterations"),
                "includes_cold": isinstance(marker.get("stats"), dict), "message": report.get("message"),
                "phase": phase, "phase_state": phase_state,
                "penalized_wall_seconds": row["quality_penalized_wall_seconds"],
                "penalized_numerical_seconds": row["quality_penalized_numerical_seconds"],
                "process_error": row.get("error"),
            })
        stats.update(statuses=dict(statuses), classifications=dict(classifications), failures=dict(failures),
                     warm_statuses=dict(warm_statuses), route_quality=dict(route_quality),
                     cases_with_cold_core=sum(row["includes_cold"] for row in details),
                     phase_counts=dict(phase_counts), phase_outcomes=dict(phase_outcomes),
                     rows=details)
        for metric, field in scoring.scoring.METRICS.items():
            stats[f"{metric}_sgm10_seconds"] = engine.p.compare_lp.shifted_geometric_mean([row[field] for row in group])
        arms[arm] = stats
    outcomes = Counter()
    pairs = []
    by_arm = {arm: {(row["model_index"], row["repetition"]): row for row in info["rows"]}
              for arm, info in arms.items()}
    for i in models:
        for j in repeats:
            a, b = (by_arm[arm][i, j] for arm in ARMS)
            require(a["input"] == b["input"], "诊断配对模型不同")
            outcome = "/".join("pass" if row["quality_pass"] else "fail" for row in (a, b))
            outcomes[outcome] += 1
            pairs.append({"model_index": i, "repetition": j, "input": a["input"], "outcome_on_then_off": outcome,
                          "presolve_on": {"run_index": a["run_index"], "status": a["status"],
                                          "route": a["cold_route"], "phase_state": a["phase_state"],
                                          "quality_failure": a["quality_failure"]},
                          "presolve_off": {"run_index": b["run_index"], "status": b["status"],
                                           "route": b["cold_route"], "phase_state": b["phase_state"],
                                           "quality_failure": b["quality_failure"]}})
    reference = read(REFERENCE)
    return {
        "round": 270, "role": "diagnostic_only", "scored": False, "stage": STAGE, "processes": len(rows),
        "model_count": plan["model_count"], "repeats": plan["repeats"], "threads": plan["threads"],
        "wall_penalty_seconds": plan["wall_timeout"], "numerical_penalty_seconds": plan["time_limit"],
        "presolve_structure_protocol": {
            "reduced": "Cold core callback may appear once and must carry literal null iteration. A detached copy "
                       "uses the zero label solely for legacy presolve shape validation. The raw callback, oracle "
                       "numerics and official IPM zero-work counters stay untouched.",
            "disabled": "Presolve off validates the original disabled marker using the frozen disabled format.",
            "cold_primal": "After verified objective restoration the cold primal route may finish with no diagnostic "
                           "nonbasic ledger. Entry dual, final primal and basis checks remain required. Original "
                           "primal feasibility, dual feasibility and gap remain mandatory in the common quality gate.",
        },
        "sgm_shift_seconds": plan["sgm_shift"], "compiler_profile_mode": plan["compiler_profile_mode"],
        "arms": arms, "paired_outcomes_on_then_off": dict(outcomes), "pairs": pairs,
        "models_failing_all_four": sum(not any(keyed[arm, i, j]["quality_pass"] for arm in ARMS for j in repeats)
                                       for i in models),
        "historical_reference_only": {arm: {key: reference["arms"][arm][key] for key in
            ("quality", "runs", "wall_sgm10_seconds", "numerical_sgm10_seconds")} for arm in ("baseline", "highs")},
        "prior_release_result_sha256": plan["prior_release_result_sha256"],
        "default_adopted": False, "final_stage_parity": False,
    }


def report_text(result):
    lines = ["# 第 270 轮冷单纯形诊断", "",
             "同一 C++ 程序在 91 个公开 LP 各重复两次，共 364 次。两组均使用 1 线程、5 秒数值预算、"
             "35 秒墙钟时限和原模型质量规则。失败按相同上限计入，SGM10 平移量为 10 秒。", "",
             "| 冷求解入口 | 达标 | 两次均达标的模型 | 两次均失败的模型 | 墙钟 SGM10（毫秒） | 数值 SGM10（毫秒） |",
             "| --- | ---: | ---: | ---: | ---: | ---: |"]
    labels = {"presolve_on": "先做公共预处理", "presolve_off": "直接求原模型"}
    for arm, stats in result["arms"].items():
        lines.append(f"| {labels[arm]} | {stats['quality']}/{stats['runs']} | {stats['all_repeats_pass_models']}/91 | "
                     f"{stats['both_repeats_fail_models']}/91 | {1000*stats['wall_sgm10_seconds']:.3f} | "
                     f"{1000*stats['numerical_sgm10_seconds']:.3f} |")
    if result["compiler_profile_mode"] == "unprofiled":
        lines += ["", "两组共用同一诊断可执行文件。单独重编的 IPM 对象使用无 PGO 配置，其余对象沿用正式构建。"]
    lines += ["", "| 冷求解入口 | 记录可行化阶段的运行 | 启动可行化 | 可行化步数 | 恢复原目标 | 恢复后通过原模型质量 |",
              "| --- | ---: | ---: | ---: | ---: | ---: |"]
    for arm, stats in result["arms"].items():
        counts = stats["phase_counts"]
        parts = ["records", "feasibility_started", "steps", "objective_restored", "restored_and_original_quality_pass"]
        lines.append(f"| {labels[arm]} | " + " | ".join(str(counts.get(field, 0)) for field in parts) + " |")
    lines += ["", f"两种入口四次均失败的模型共 {result['models_failing_all_four']}/91 题。",
              "逐次原状态、原始分类、失败原因和迭代数保存在 summary.json。"
              "第 269 轮正式与 HiGHS 的原成绩仅供历史参考，本轮不计入正式固定排名。"]
    return "\n".join(lines) + "\n"


def analyze(action, plan, engine, path, output):
    raw, captured = output / "runs.jsonl", output / "run-proof.json"
    summary_path, analysis_path = output / "summary.json", output / "analysis-proof.json"
    held = [path, raw, captured, plan[ARMS[0]]]
    if action == "verify":
        held.extend([summary_path, analysis_path])
    with engine.share().hold_readonly(held):
        first = read(captured)
        plan_hash, raw_hash = sha(path), sha(raw)
        require(first["round"] == 270 and first["role"] == "diagnostic_only" and first["scored"] is False
                and first["stage"] == STAGE and first["process_token"] != TOKEN and first["plan_sha256"] == plan_hash
                and first["raw_sha256"] == raw_hash and first["raw_path"] == str(raw)
                and first["processes"] == len(plan["jobs"])
                and first["image_sha256"] == {arm: plan[f"{arm}_sha256"] for arm in ARMS}, "原始诊断凭据不同")
        with raw.open(encoding="utf-8") as stream:
            rows = [engine.p.benchmark.strict_json(line) for line in stream]
        value = summarize(rows, plan, engine)
        value.update(plan_sha256=plan_hash, raw_sha256=raw_hash)
        receipt = {"round": 270, "role": "diagnostic_only", "scored": False, "process_token": TOKEN,
                   "presolve_structure_protocol": value["presolve_structure_protocol"],
                   "run_token": first["process_token"], "plan_sha256": plan_hash, "raw_sha256": raw_hash,
                   "run_proof_sha256": sha(captured)}
        if action == "analyze":
            save(summary_path, value)
            save(analysis_path, {**receipt, "summary_sha256": sha(summary_path)})
        else:
            analysis = read(analysis_path)
            require(engine.identical(value, read(summary_path)) and analysis["summary_sha256"] == sha(summary_path)
                    and all(analysis[key] == digest for key, digest in receipt.items() if key != "process_token")
                    and len({analysis["process_token"], first["process_token"], TOKEN}) == 3, "独立重放与分析不同")
            report = output / "report.md"
            with report.open("x", encoding="utf-8", newline="\n") as stream:
                stream.write(report_text(value))
            save(output / "replay-proof.json", {**receipt, "fully_identical": True,
                 "summary_sha256": sha(summary_path), "analysis_proof_sha256": sha(analysis_path),
                 "report_sha256": sha(report)})
    print(json.dumps({"arms": {arm: {key: count for key, count in stats.items() if key != "rows"}
                      for arm, stats in value["arms"].items()},
                      "models_failing_all_four": value["models_failing_all_four"]}, ensure_ascii=False), flush=True)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("action", choices=("freeze", "check", "run", "analyze", "verify"))
    parser.add_argument("--mode", choices=("strict", "fresh-use", "unprofiled"), required=True)
    parser.add_argument("--stock-sha")
    parser.add_argument("--candidate-sha")
    parser.add_argument("--matched-sha")
    parser.add_argument("--sha")
    args = parser.parse_args()
    path, output = HERE / f"{args.mode}.json", HERE / f"{args.mode}-run"
    if args.action == "freeze":
        require(args.stock_sha and args.candidate_sha and (args.matched_sha or args.mode != "fresh-use"),
                "先绑定两份构建与适用的匹配凭据")
        digests = {"stock": args.stock_sha, "candidate": args.candidate_sha}
        if args.mode == "fresh-use":
            digests["matched"] = args.matched_sha
    else:
        require(args.sha and sha(path) == args.sha, "冻结计划散列不同")
        digests = read(path)["build_proof_sha256"]
    plan, engine = make_plan(args.mode, digests)
    if args.action == "freeze":
        save(path, plan)
        print(sha(path), flush=True)
        return
    require(engine.identical(read(path), plan), "诊断计划无法重建")
    if args.action == "check":
        print(f"已核对 {len(plan['jobs'])} 条固定单线程诊断任务。", flush=True)
    elif args.action == "run":
        capture(plan, engine, path, output)
    else:
        analyze(args.action, plan, engine, path, output)


if __name__ == "__main__":
    main()
