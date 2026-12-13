"""第 269 轮辅助阶段零步重选的固定公开 LP 对照。"""

import argparse
from collections import Counter
from hashlib import file_digest
from importlib.util import module_from_spec, spec_from_file_location
import json
import os
from pathlib import Path
import re
import sys
from uuid import uuid4

sys.dont_write_bytecode = True
HERE = Path(__file__).resolve().parent
EXPERIMENT = HERE.parent
ROOT = HERE.parents[2]
PARENT = ROOT / ".tools/solver-r266-20261205/public"
SCHEDULE_PARENT = ROOT / ".tools/solver-r268-20261205/public"
PRIOR_RUN = SCHEDULE_PARENT / "fresh-use-run"
PRIOR_RAW_SHA = "c1c759ae8bf4050a37b733ce3d5ad1faf00459cb8539ffc1fb19d5ccd9132d50"
TIE_COUNTERS = ("dual_phase_one_zero_ties", "dual_phase_one_pivot_reselected")
PIVOT_WITNESS = ("dual_phase_one_last_legacy_abs_pivot", "dual_phase_one_last_best_abs_pivot")
STUDY_COUNTERS = ("dual_phase_one_attempts", "dual_phase_one_restores", "dual_phase_one_steps",
                  *TIE_COUNTERS, "zero_steps", "dual_zero_steps", "dual_steps_completed",
                  "solve_n_started", "solve_t_started")
WORK_COUNTERS = ("ipm_iterations", "ipm_factorizations", "ipm_homogeneous_direction_solves",
                 "ipm_refinement_steps")
PARENTS = {
    SCHEDULE_PARENT / "performance.py": "e78cb08e5061a6781f28c1e492b6988902c5e37b425b57c42e57ac7ad0e69f0a",
    SCHEDULE_PARENT / "fresh-use.json": "ab9788d38337b87c5208f9911b7f176c875b7c49ffb621868a666c42f6f39cc8",
    SCHEDULE_PARENT / "fresh-use-run/replay-proof.json": "650f6146f7b445974bf312a0480b0b3ddf12385dffa6bc835278311642ab4e0f",
    PRIOR_RUN / "runs.jsonl": PRIOR_RAW_SHA,
    PRIOR_RUN / "run-proof.json": "84a8ddd62a4878b40e9a203f75909c48fb5b55b6d8a1dc9baae6ec5d8635d0fd",
    PARENT / "performance.py": "5ee9ff1edede2e6bc98dd8ecd51a548833d33afda6099955dca3ae1164136fd6",
    PARENT / "fresh-use.json": "9603197114a94530bdfecbe8be038e1d63589d7b7985550be6734da10a74cc9a",
    PARENT / "fresh-use-run/replay-proof.json": "85af4915661501667b5562a5d8ec020669a37d0dab32fd5cc28879515ac61324",
}
WARM = ROOT / "include/solver/detail/warm_cleanup.hpp"
CROSSOVER = ROOT / "include/solver/detail/ipm_crossover_state.hpp"
OVERLAYS = {
    WARM: ("candidate_source_sha256", "67789539175d234a179a46d7e69c295167e82facf9a5245f7148af9515782c31"),
    CROSSOVER: ("candidate_crossover_source_sha256", "c6dc294ae992259e7beda316a79dfa54180f7388600d310f62c88e644c4aac29"),
}
ARMS = ("baseline", "stock", "candidate", "highs")
LABELS = {"baseline": "正式 C++ R230", "stock": "同构建原算法",
          "candidate": "辅助阶段零步重选候选", "highs": "HiGHS 1.15.1"}
STAGE = "full_lp_primary"
TOKEN = uuid4().hex


def sha(path):
    with Path(path).open("rb") as stream:
        return file_digest(stream, "sha256").hexdigest()


path = PARENT / "performance.py"
if sha(path) != PARENTS[path]:
    raise ValueError("上轮可重放计分实现散列不同")
spec = spec_from_file_location("r269_pinned_r266", path)
previous = module_from_spec(spec)
spec.loader.exec_module(previous)
require, read, save, protect = previous.require, previous.read, previous.save, previous.protect


def inside(directory, path):
    path = Path(path).resolve()
    require(path.is_relative_to(directory) and path != directory, f"构建原件超出隔离目录 {path}")
    return path


def bind_build(locks, mode, arm, digest, engine):
    label = f"{'fresh' if mode == 'fresh-use' else mode}-{arm}"
    directory = EXPERIMENT / label
    receipt = protect(locks, directory / "proof.json", digest)
    proof = read(receipt)
    require(proof["round"] == 269 and proof["role"] == "isolated_shared_warm_cleanup_relink"
            and proof["passed"] is True and proof["arm"] == arm and proof["mode"] == mode
            and (proof["formal_source_count"], proof["formal_release_count"]) == (159, 5)
            and proof["formal_sha256"] == engine.CURRENT_SHA and proof["formal_graph_sha256"] == previous.GRAPH_SHA,
            f"隔离构建身份不同 {receipt}")
    require(proof.get("timed", False) is False, f"构建凭据混入公开跑分 {receipt}")
    executable = protect(locks, inside(directory, proof["exe"]), proof["exe_sha256"])
    require(executable == directory / "solver-r269.exe", f"隔离程序身份不同 {receipt}")
    protect(locks, inside(directory, proof["link_map"]), proof["link_map_sha256"])
    for item, expected in proof["locked_inputs"].items():
        protect(locks, item, expected)
    require(set(proof["objects"]) == set(proof["archives"]) == {"ipm", "simplex"},
            f"隔离构建边范围不同 {receipt}")
    for edge, record in proof["objects"].items():
        require(record["compile_returncode"] == 0 and record["passed"] is True, "隔离对象编译失败")
        for key in ("object", "deps", "compile_log"):
            protect(locks, inside(directory, record[key]), record[f"{key}_sha256"])
        archive = proof["archives"][edge]
        protect(locks, inside(directory, archive["path"]), archive["sha256"])
    if mode == "strict" and arm == "stock":
        require(proof["normalized_stock_match"] is True, "严格原算法映像未重现正式版")
    if mode == "fresh-use":
        profile = protect(locks, proof["profile_path"], proof["profile_sha256"])
        for record in proof["objects"].values():
            options = tuple(item for item in record["compile_argv"] if item.startswith("-fprofile-use="))
            require(len(options) == 1 and Path(options[0].split("=", 1)[1]).resolve() == profile,
                    f"重训编译未绑定实际计数 {receipt}")
    if arm == "candidate":
        for record in proof["objects"].values():
            argv = record["compile_argv"]
            require(argv.count("-ivfsoverlay") == 1, "候选编译缺少唯一覆盖参数")
            overlay = protect(locks, inside(EXPERIMENT, argv[argv.index("-ivfsoverlay") + 1]), proof["overlay_sha256"])
            roots = read(overlay)["roots"]
            require(len(roots) == 2 and {Path(item["name"]).resolve() for item in roots} == OVERLAYS.keys(),
                    "候选覆盖了暖基实现和诊断以外的源文件")
            for item in roots:
                key, original_digest = OVERLAYS[Path(item["name"]).resolve()]
                bound = inside(EXPERIMENT, item["external-contents"])
                require(proof[key] != original_digest, f"候选覆盖内容与原文件相同 {bound}")
                protect(locks, bound, proof[key])
    else:
        require(proof["overlay_sha256"] is None and all(proof[key] is None for key, _ in OVERLAYS.values()),
                "原算法混入候选源文件")
    return proof


def make_plan(mode, digests):
    base, engine, _, comparator, locks = previous.previous.sibling.base.context()
    for path, expected in PARENTS.items():
        protect(locks, path, expected)
    for path, (_, digest) in OVERLAYS.items():
        protect(locks, path, digest)
    protect(locks, Path(__file__))
    inherited = read(SCHEDULE_PARENT / "fresh-use.json")
    replay = read(PRIOR_RUN / "replay-proof.json")
    prior_capture = read(PRIOR_RUN / "run-proof.json")
    require(prior_capture["round"] == 268 and prior_capture["processes"] == 728
            and prior_capture["raw_sha256"] == replay["raw_sha256"] == PRIOR_RAW_SHA
            and prior_capture["plan_sha256"] == replay["plan_sha256"]
            and prior_capture["image_sha256"]["candidate"] == inherited["candidate_sha256"],
            "历史候选只用于数值轨迹的原件身份不同")
    require(inherited["round"] == replay["round"] == 268 and replay["fully_identical"] is True
            and inherited["stage"] == STAGE and inherited["current_host_identity_sha256"] == base["current_host_identity_sha256"]
            and PARENTS[SCHEDULE_PARENT / "fresh-use.json"] == replay["plan_sha256"]
            and inherited["baseline"] == base["baseline"] == str(engine.BASELINE)
            and inherited["highs"] == base["highs"] == str(engine.HIGH)
            and inherited["baseline_sha256"] == engine.CURRENT_SHA and inherited["highs_sha256"] == engine.HIGH_SHA
            and all(inherited[key] == value for key, value in engine.RESOURCES.items()), "上轮固定对照身份不同")
    scheduled = previous.schedule(base["jobs"], {arm: inherited[arm] for arm in ARMS})
    require(engine.identical(scheduled, inherited["jobs"]), "上轮公开任务、顺序或选项无法重建")
    protect(locks, inherited["baseline"], engine.CURRENT_SHA)
    protect(locks, inherited["highs"], engine.HIGH_SHA)
    plan = {key: inherited[key] for key in (*engine.RESOURCES, "repo", "validation_protocol", "baseline",
                                            "baseline_sha256", "highs", "highs_sha256",
                                            "current_host_identity_sha256")}
    stock = bind_build(locks, mode, "stock", digests["stock"], engine)
    candidate = bind_build(locks, mode, "candidate", digests["candidate"], engine)
    require(stock["exe_sha256"] != candidate["exe_sha256"]
            and stock["header_consumers"] == candidate["header_consumers"], "匹配程序或依赖闭包不同")
    for edge in ("ipm", "simplex"):
        require(all(stock["objects"][edge][key] == candidate["objects"][edge][key] for key in
                    ("target", "source", "formal_compile_argv", "formal_object_sha256"))
                and all(stock["archives"][edge][key] == candidate["archives"][edge][key] for key in
                        ("members", "unchanged_member_sha256")), f"匹配构建输入不同 {edge}")
    if mode == "fresh-use":
        path = protect(locks, EXPERIMENT / "matched-build-proof.json", digests["matched"])
        proof = read(path)
        require(proof["round"] == 269 and proof["passed"] is True
                and proof["refreshed_stock_matches_formal_pe_normalized"] is True
                and proof["official_sha256"] == engine.CURRENT_SHA, "匹配重训构建或 stock 映像资格不同")
        for arm, arm_proof in (("stock", stock), ("candidate", candidate)):
            record = proof["builds"][arm]
            require(record["sha256"] == digests[arm] and record["exe_sha256"] == arm_proof["exe_sha256"]
                    and record["exe"] == arm_proof["exe"], f"配对重训与编译凭据不同 {arm}")
            training = proof["training_proofs"][arm]
            protect(locks, training["path"], training["sha256"])
    for arm, proof in (("stock", stock), ("candidate", candidate)):
        plan.update({arm: proof["exe"], f"{arm}_sha256": proof["exe_sha256"]})
    plan.update(round=269, stage=STAGE, role="r269_fixed_public_matched", preflight_only=False,
                compiler_profile_mode=mode, build_proof_sha256=digests, protected=locks,
                schedule_parent_sha256=replay["plan_sha256"],
                jobs=previous.schedule(base["jobs"], {arm: plan[arm] for arm in ARMS}))
    require(len(plan["jobs"]) == len(inherited["jobs"]) == 728, "四臂固定公开任务分母不同")
    for job in plan["jobs"]:
        engine.p.check_command(job["entry"])
    engine.p.check_protected(plan)
    return plan, engine, comparator


def capture(plan, engine, path, output):
    require(not output.exists() and not any(
            name.upper().startswith(("SOLVER_NORMAL_", "SOLVER_AAT_UPDATE_OBSERVATION_", "SOLVER_R", "SOLVER_V"))
            or name.upper() == "LLVM_PROFILE_FILE" for name in os.environ), "输出已存在，或环境已有额外运行开关")
    raw = output / "runs.jsonl"
    plan_hash = sha(path)
    worker = engine.old.imported(engine.WORKER, "r269_frozen_lp_worker")
    validator = engine.p.load_validator(plan)
    with engine.share().hold_readonly([path, *(plan[arm] for arm in ARMS)]):
        engine.p.check_protected(plan)
        output.mkdir(parents=True, exist_ok=False)
        with raw.open("x", encoding="utf-8", newline="\n") as stream:
            for index, job in enumerate(plan["jobs"]):
                arm = previous.mapped_arm(job["arm"])
                with engine.child_launch(engine.p, job["entry"]["command"], arm, job["environment"]) as actual:
                    row = worker.execute(job, plan, index, validator, engine.p)
                row["actual_child_environment"] = actual
                stream.write(json.dumps(row, ensure_ascii=False, allow_nan=False) + "\n")
                stream.flush()
                if (index + 1) % 60 == 0 or index + 1 == len(plan["jobs"]):
                    print(f"{index + 1}/{len(plan['jobs'])}", flush=True)
            os.fsync(stream.fileno())
        engine.p.check_protected(plan)
        require(sha(path) == plan_hash, "捕获期间计划发生变化")
    save(output / "run-proof.json", {
        "round": 269, "stage": STAGE, "process_token": TOKEN, "plan_sha256": plan_hash,
        "raw_sha256": sha(raw), "raw_path": str(raw), "processes": len(plan["jobs"]),
        "compiler_profile_mode": plan["compiler_profile_mode"],
        "image_sha256": {arm: plan[f"{arm}_sha256"] for arm in ARMS},
    })


def warm_path(row):
    cross = row["crossover_marker"] or {}
    event = cross.get("last") or {}
    warm = event.get("warm") or {}
    stats = warm.get("stats") or {}
    return {
        "crossover_status": event.get("crossover_status"), "warm_status": warm.get("status"),
        "crossover_adopted": cross.get("adopted"), "dual_entered": stats.get("dual_entered"),
        "dual_pivots": stats.get("dual_pivots"), "bound_flips": stats.get("bound_flips"),
        "dual_steps_started": stats.get("dual_steps_started"), "dual_steps_completed": stats.get("dual_steps_completed"),
        "rebuild_started": stats.get("rebuild_started"), "rebuild_completed": stats.get("rebuild_completed"),
        "solve_n_started": (stats.get("solve_n") or {}).get("started"),
        "solve_t_started": (stats.get("solve_t") or {}).get("started"),
        "initial_checks": stats.get("initial_checks"), "dual_entry_checks": stats.get("dual_entry_checks"),
        "last_checks": stats.get("last_checks"),
        "dual_phase_one_attempts": stats.get("dual_phase_one_attempts", 0),
        "dual_phase_one_restores": stats.get("dual_phase_one_restores", 0),
        "dual_phase_one_steps": stats.get("dual_phase_one_steps", 0),
        "zero_steps": stats.get("zero_steps", 0), "dual_zero_steps": stats.get("dual_zero_steps", 0),
        **{key: stats.get(key, 0) for key in TIE_COUNTERS},
        **{key: stats.get(key) for key in PIVOT_WITNESS},
    }


def warm_comparison(rows, engine, comparator):
    by_arm = {arm: {(r["model_index"], r["repetition"]): r for r in rows if r["arm"] == arm}
              for arm in ("stock", "candidate")}
    transitions, pairs, unexpected_changes = Counter(), [], []
    unaffected_exact = 0
    counts = {arm: Counter() for arm in by_arm}
    for key, stock in sorted(by_arm["stock"].items()):
        candidate = by_arm["candidate"][key]
        before, after = warm_path(stock), warm_path(candidate)
        if not after["dual_phase_one_attempts"]:
            fields = previous.previous.trace_differences(candidate, stock, engine, comparator)
            if fields:
                unexpected_changes.append({"model_index": key[0], "repetition": key[1],
                                           "field_count": len(fields), "first_fields": fields[:12]})
            else:
                unaffected_exact += 1
        comparable = bool(stock["quality_pass"] and candidate["quality_pass"])
        if comparable:
            transitions[f"{before['warm_status']} -> {after['warm_status']}"] += 1
            for arm, path in (("stock", before), ("candidate", after)):
                counts[arm]["matched_quality_pairs"] += 1
                counts[arm]["warm_attempted"] += path["warm_status"] is not None
                counts[arm]["warm_accepted"] += path["warm_status"] == "accepted"
                for name in ("crossover_adopted", "bound_flips", "rebuild_started", "rebuild_completed",
                             "solve_n_started", "solve_t_started", "dual_entered", "dual_pivots",
                             "dual_steps_started", "dual_steps_completed", "dual_phase_one_attempts",
                             "dual_phase_one_restores", "dual_phase_one_steps", "zero_steps", "dual_zero_steps",
                             *TIE_COUNTERS):
                    counts[arm][name] += path[name] or 0
                counts[arm]["zero_tie_runs"] += path[TIE_COUNTERS[0]] > 0
                counts[arm]["pivot_reselected_runs"] += path[TIE_COUNTERS[1]] > 0
        if before != after:
            pairs.append({"model_index": key[0], "repetition": key[1], "input": stock["input"],
                          "both_quality_pass": comparable, "stock": before, "candidate": after})
    return {"comparable_warm_status_transitions": dict(transitions),
            "totals": {arm: dict(count) for arm, count in counts.items()}, "changed_warm_pairs": pairs,
            "inactive_non_time_exact": unaffected_exact, "inactive_non_time_differences": unexpected_changes}


def omit_tie_counts(row):
    diagnostic_fields = (*TIE_COUNTERS, *PIVOT_WITNESS)
    if row["crossover_marker_error"] is not None or not any(key in row["stderr"] for key in diagnostic_fields):
        return row
    fields = "|".join(diagnostic_fields)
    scalar = r"(?:null|-?[0-9]+(?:\.[0-9]+)?(?:[eE][+-]?[0-9]+)?)"
    pattern = re.compile(rf',\s*"(?:{fields})"\s*:\s*{scalar}(?=\s*[,}}])')
    # Preserve the exact decimal representations used by the historical comparator.
    lines = (pattern.sub("", line) if line.startswith("V117_CROSSOVER ") else line
             for line in row["stderr"].splitlines(keepends=True))
    return {**row, "stderr": "".join(lines)}


def compare_numeric_history(rows, engine, comparator):
    old = read(SCHEDULE_PARENT / "fresh-use.json")
    validator = engine.p.load_validator(old)
    historical = {}
    with (PRIOR_RUN / "runs.jsonl").open(encoding="utf-8") as stream:
        for index, (line, job) in enumerate(zip(stream, old["jobs"], strict=True)):
            if job["arm"] != "candidate":
                continue
            row = engine.p.benchmark.strict_json(line)
            arm, model, repeat = previous.previous.verify_run_row(row, job, old, index, engine, validator)
            key = model, repeat
            require(arm == "candidate" and key not in historical and row["quality_pass"],
                    f"第 268 轮历史候选原始任务不同 {key}")
            historical[key] = row

    compared = []
    totals = {label: Counter() for label in ("r268", "r269")}
    for row in rows:
        if row["arm"] != "candidate":
            continue
        key = row["model_index"], row["repetition"]
        ref = historical.pop(key)
        require(row["model_sha256"] == ref["model_sha256"] and row["input"] == ref["input"],
                f"第 268 轮模型身份不同 {key}")
        differences = previous.previous.trace_differences(omit_tie_counts(row), ref, engine, comparator)
        old_path, new_path = warm_path(ref), warm_path(row)
        for label, item, path in (("r268", ref, old_path), ("r269", row, new_path)):
            totals[label].update({name: int(path[name] or 0) for name in STUDY_COUNTERS})
            report = item["report"] or {}
            totals[label].update({name: int(report.get(name) or 0) for name in WORK_COUNTERS})
            totals[label]["warm_accepted"] += path["warm_status"] == "accepted"
            totals[label]["crossover_adopted"] += bool(path["crossover_adopted"])
        compared.append({
            "model_index": key[0], "repetition": key[1], "input": row["input"],
            "valid_quality": bool(row["quality_pass"]), "field_count": len(differences), "first_fields": differences[:12],
            "old_warm": old_path, "new_warm": new_path,
            "old_hsd": {key: (ref["report"] or {}).get(key) for key in WORK_COUNTERS},
            "new_hsd": {key: (row["report"] or {}).get(key) for key in WORK_COUNTERS},
        })
    require(not historical and len(compared) == 182, "历史数值轨迹分母不完整")
    outside = [pair for pair in compared if pair["field_count"] and not pair["new_warm"][TIE_COUNTERS[1]]]
    return {"comparison": "non_time_trajectory_only", "older_round": 268, "pairs": len(compared),
            "non_time_exact_pairs": sum(not pair["field_count"] for pair in compared),
            "different_pairs_without_reselection": outside,
            "totals": {arm: dict(counts) for arm, counts in totals.items()},
            "changed_or_applied_pairs": [pair for pair in compared if pair["field_count"]
                or any(pair["new_warm"][key] for key in TIE_COUNTERS)]}


def render_report(result):
    lines = ["# 第 269 轮固定单线程公开 LP 对照", "",
             f"构建模式为 {result['compiler_profile_mode']}。91 个公开 LP 各重复两次。"
             "各臂在同机使用 1 线程、5 秒数值预算、35 秒墙钟时限、原模型质量和超时检查。"
             "SGM10 的平移量为 10 秒，表格显示单位为毫秒。", "",
             "| 配置 | 达标 | 墙钟 SGM10（毫秒） | 数值 SGM10（毫秒） |", "| --- | ---: | ---: | ---: |"]
    for arm, value in result["arms"].items():
        lines.append(f"| {LABELS[arm]} | {value['quality']}/{value['runs']} | "
                     f"{1000*value['wall_sgm10_seconds']:.3f} | {1000*value['numerical_sgm10_seconds']:.3f} |")
    wall = result["comparisons"]["candidate/stock"]["wall"]
    lo, hi = wall["ratio_ci95"]
    lines += ["", f"候选相对同构建原算法的墙钟变化为 {wall['percent_change']:+.3f}%，"
               f"模型配对比值的 95% 区间为 [{lo:.6f}, {hi:.6f}]。",
               f"同构建原算法与正式版的非计时结果有 {result['stock_official_exact_pairs']}/182 对逐项相同。"]
    lines += ["", "以下为候选与同构建原算法均通过质量检查的配对。", "",
              "| 暖基统计 | 原算法 | 候选 |", "| --- | ---: | ---: |"]
    labels = {"dual_phase_one_attempts": "辅助可行性阶段尝试", "dual_phase_one_restores": "恢复原问题",
              "dual_phase_one_steps": "辅助可行性阶段步数",
              TIE_COUNTERS[0]: "辅助零步并列", TIE_COUNTERS[1]: "辅助零步重选",
              "zero_steps": "全部暖基零步", "dual_zero_steps": "原对偶零步",
              "bound_flips": "单纯形步骤翻界", "rebuild_started": "重建开始", "rebuild_completed": "重建完成",
              "solve_n_started": "基本值求解开始", "solve_t_started": "转置求解开始",
              "dual_entered": "进入对偶单纯形", "dual_steps_started": "对偶步开始",
              "dual_steps_completed": "对偶步完成", "warm_accepted": "暖基通过",
              "crossover_adopted": "采用交叉解"}
    totals = result["warm_basis"]["totals"]
    for key, label in labels.items():
        lines.append(f"| {label} | {totals['stock'].get(key, 0)} | {totals['candidate'].get(key, 0)} |")
    warm = result["warm_basis"]
    lines += ["", f"未启动辅助阶段的配对中，{warm['inactive_non_time_exact']} 对非计时结果逐项一致，"
               f"{len(warm['inactive_non_time_differences'])} 对存在差异。",
               "所有质量失败均保留在原始捕获和汇总。暖基入口及后续路径见逐对汇总。"]
    history = result["numeric_history"]
    lines += ["", f"与第 268 轮候选的 {history['pairs']} 条历史数值轨迹比较，"
              f"{history['non_time_exact_pairs']} 条逐项一致。此比较只使用非计时结果。"]
    return "\n".join(lines) + "\n"


def analyze(action, plan, engine, comparator, path, output):
    raw, captured = output / "runs.jsonl", output / "run-proof.json"
    summary, analyzed = output / "summary.json", output / "analysis-proof.json"
    held = [path, raw, captured, PRIOR_RUN / "runs.jsonl", *(plan[arm] for arm in ARMS)]
    if action == "verify":
        held.extend([summary, analyzed])
    with engine.share().hold_readonly(held):
        run = read(captured)
        plan_hash, raw_hash = sha(path), sha(raw)
        require(run["round"] == 269 and run["stage"] == STAGE and run["process_token"] != TOKEN
                and run["plan_sha256"] == plan_hash and run["raw_sha256"] == raw_hash
                and run["raw_path"] == str(raw) and run["processes"] == len(plan["jobs"])
                and run["compiler_profile_mode"] == plan["compiler_profile_mode"]
                and run["image_sha256"] == {arm: plan[f"{arm}_sha256"] for arm in ARMS}, "独立捕获凭据不同")
        with raw.open(encoding="utf-8") as stream:
            rows = [engine.p.benchmark.strict_json(line) for line in stream]
        result = previous.summarize(rows, plan, engine, comparator)
        result.update(round=269, plan_sha256=plan_hash, raw_sha256=raw_hash,
                      warm_basis=warm_comparison(rows, engine, comparator),
                      numeric_history=compare_numeric_history(rows, engine, comparator))
        result["eligible_for_confirmation"] &= (
            result["stock_official_exact_pairs"] == 182
            and not result["warm_basis"]["inactive_non_time_differences"]
            and not result["numeric_history"]["different_pairs_without_reselection"]
        )
        witness = {"round": 269, "process_token": TOKEN, "run_token": run["process_token"],
                   "plan_sha256": plan_hash, "raw_sha256": raw_hash, "run_proof_sha256": sha(captured)}
        if action == "analyze":
            save(summary, result)
            save(analyzed, {**witness, "summary_sha256": sha(summary)})
        else:
            last = read(analyzed)
            require(engine.identical(result, read(summary)) and last["summary_sha256"] == sha(summary)
                    and all(last[key] == digest for key, digest in witness.items() if key != "process_token")
                    and len({last["process_token"], run["process_token"], TOKEN}) == 3, "独立复算发生漂移")
            report = output / "report.md"
            with report.open("x", encoding="utf-8", newline="\n") as stream:
                stream.write(render_report(result))
            save(output / "replay-proof.json", {**witness, "fully_identical": True, "summary_sha256": sha(summary),
                 "analysis_proof_sha256": sha(analyzed), "report_sha256": sha(report)})
    print(json.dumps({"action": action, "arms": result["arms"], "comparisons": result["comparisons"],
                      "eligible_for_confirmation": result["eligible_for_confirmation"]}, ensure_ascii=False), flush=True)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("action", choices=("freeze", "check", "run", "analyze", "verify"))
    parser.add_argument("--mode", choices=("strict", "fresh-use"), required=True)
    parser.add_argument("--stock-sha")
    parser.add_argument("--candidate-sha")
    parser.add_argument("--matched-sha")
    parser.add_argument("--sha")
    args = parser.parse_args()
    path, output = HERE / f"{args.mode}.json", HERE / f"{args.mode}-run"
    if args.action == "freeze":
        require(args.stock_sha and args.candidate_sha and (args.matched_sha or args.mode == "strict"),
                "先绑定本轮两份编译和适用的匹配凭据 SHA")
        digests = {"stock": args.stock_sha, "candidate": args.candidate_sha}
        if args.mode == "fresh-use":
            digests["matched"] = args.matched_sha
    else:
        require(args.sha and sha(path) == args.sha, "冻结计划散列不同")
        digests = read(path)["build_proof_sha256"]
    plan, engine, comparator = make_plan(args.mode, digests)
    if args.action == "freeze":
        save(path, plan)
        print(sha(path), flush=True)
        return
    require(engine.identical(read(path), plan), "固定公开计划无法重建")
    if args.action == "check":
        print(f"已核对 {len(plan['jobs'])} 条单线程固定任务。", flush=True)
    elif args.action == "run":
        capture(plan, engine, path, output)
    else:
        analyze(args.action, plan, engine, comparator, path, output)


if __name__ == "__main__":
    main()
