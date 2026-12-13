"""对照第 274 轮 齐次 Newton 首验残差延迟写回与同构建原算法，按固定公开 LP 协议独立捕获和复算。"""

import argparse
from collections import Counter
from copy import deepcopy
from hashlib import file_digest
from importlib.util import module_from_spec, spec_from_file_location
from itertools import product
import json
import math
import os
from pathlib import Path
import random
import statistics
import sys
from types import SimpleNamespace
from uuid import uuid4

sys.dont_write_bytecode = True
HERE = Path(__file__).resolve().parent
EXPERIMENT = HERE.parent
ROOT = HERE.parents[2]
ARCHIVED = ROOT / "knowledge/experiments/data/2026-12-05-dsyrk-beta-zero/evidence/public"
PREVIOUS = ROOT / ".tools/solver-r264-20261205/phase1-certified-public/performance.py"
PINS = {
    PREVIOUS: "9c140c7f1a73062f1e830bf565d51563f835ad28cd4eb033967f65d3f4ebfed1",
    ARCHIVED / "plan.json": "3b9a912af671df7ba4e304b5c5ebe845463b0833dc3f19f02489af1a5fa7aa1c",
    ARCHIVED / "run-proof.json": "e490338f52f0f4d5ef09d4dd0cf10aa3c1ffd6a1d82306dd85edc9460de9230d",
    ARCHIVED / "replay-proof.json": "b725923a095e3f891032a4e77a5ea2b2e8bb5456e0d5317e37045401c0486947",
}
SCHEDULE = ROOT / ".tools/solver-r273-20261213/public/fresh-use.json"
HEADER = ROOT / "include/solver/detail/ipm_coupled.hpp"
HEADER_SHA = "a68157e158469293a80a8e49864af625cebb00be7bf886efa8ad6bed6c2c7940"
IPM_SHA = "ae6c0528b67aaa349387fa1ff2120d592fb724a2b6f6bf18fe6323bc25102aea"
TRIAL_SHA = "5b24924f3754854f0826cab70e469b32405039d34c836ebb6b05ae3fbf44e56b"
SCHEDULE_SHA = "c67c4c74cf39a0ae01251e6f09344ccacdb4aa5b30c8965926ccb1649241d6b9"
PROFILE_SHA = "b4dcfc411f377c01b79bd34422c4a6d15321cc0de085f8f2d2da4b81c5487931"
BUILD_PROOFS = {
    "stock": "deb219b634619d8ca09b226e32c08051f284e81ab31b43ba8892fb88cb1e13a3",
    "candidate": "07b3a3f24803d8132553a54313669adf20676788a655c523bf54d9d2f6872f4e",
}
GRAPH_SHA = "68ca3bfb263be248af39a75a32b3f74c017886430e196aa037804cf8a821d270"
FORMAL_OBJECT_SHA = "a74461e191381e053daa958921dded556172844dd498fcbd4d0354f35317530a"
ARMS = ("baseline", "stock", "candidate", "highs")
EFFECTS = (("candidate", "stock"), ("candidate", "baseline"), ("candidate", "highs"),
           ("baseline", "highs"), ("stock", "baseline"))
LABELS = {"baseline": "正式 C++ R230", "stock": "同构建原算法",
          "candidate": "齐次 Newton 首验残差延迟写回候选", "highs": "HiGHS 1.15.1"}
COUNTERS = (
    "ipm_iterations", "ipm_factorizations", "ipm_unshifted_factorizations",
    "ipm_homogeneous_constant_solves", "ipm_homogeneous_direction_solves",
    "ipm_refinement_steps", "ipm_homogeneous_scaled_refinement_steps",
    "ipm_direction_retries", "ipm_structural_fallbacks", "simplex_iterations",
)
SECTIONS = {
    "verification": ("max_row_violation", "max_bound_violation"),
    "lp_optimality": ("max_dual_residual", "objective_gap", "relative_objective_gap"),
    "timings": ("read_seconds", "solve_seconds", "verification_seconds", "total_seconds"),
}
TOKEN = uuid4().hex
STAGE = "full_lp_primary"


def sha(path):
    with Path(path).open("rb") as stream:
        return file_digest(stream, "sha256").hexdigest()


if sha(PREVIOUS) != PINS[PREVIOUS]:
    raise ValueError("原单线程重放实现散列变化")
spec = spec_from_file_location("r274_pinned_protocol", PREVIOUS)
previous = module_from_spec(spec)
spec.loader.exec_module(previous)
require, read, save, protect = previous.require, previous.read, previous.save, previous.protect
scoring = previous.report263


def compile_receipt(locks, mode, arm, formal_sha):
    require(mode == "strict", "本轮仅使用未更改的正式 PGO 剖面")
    directory = EXPERIMENT / f"strict-{arm}"
    path = protect(locks, directory / "proof.json", BUILD_PROOFS[arm])
    proof = read(path)
    require(proof["round"] == 274 and proof["role"] == "isolated_ipm_relink"
            and proof["arm"] == arm and proof["mode"] == mode
            and proof["passed"] is True and proof["timed"] is False and proof["compile_returncode"] == 0
            and (proof["formal_source_count"], proof["formal_release_count"]) == (159, 5)
            and proof["formal_sha256"] == formal_sha and proof["formal_graph_sha256"] == GRAPH_SHA
            and proof["formal_object_sha256"] == FORMAL_OBJECT_SHA, f"构建凭据不匹配 {path}")
    require(proof["original_header_sha256"] == HEADER_SHA and proof["original_ipm_sha256"] == IPM_SHA
            and proof["locked_inputs"][str(HEADER)] == HEADER_SHA
            and proof["locked_inputs"][str(ROOT / "src/ipm.cpp")] == IPM_SHA,
            "正式联立求解头或内点法源文件身份不符")
    for field in ("exe", "object", "deps", "link_map"):
        artifact = protect(locks, proof[field], proof[f"{field}_sha256"])
        require(artifact.parent == directory, f"构建原件不属于该臂 {artifact}")
    require(Path(proof["exe"]) == directory / "solver-r274.exe", "程序文件名不同")
    protect(locks, directory / "compile.log", proof["compile_log_sha256"])
    archive = proof["archive"]
    require(archive["members"] == ["ipm.cpp.obj", "regularized_ldl.cpp.obj"], "IPM 归档成员不同")
    require(protect(locks, archive["path"], archive["sha256"]).parent == directory, "归档不属于该臂")
    for item, digest in proof["locked_inputs"].items():
        protect(locks, item, digest)
    argv = proof["compile_argv"]
    flags = tuple(flag for flag in argv if flag.startswith("-fprofile-use="))
    require(len(flags) == 1 and flags[0] in proof["formal_compile_argv"]
            and proof["profile_path"] is None and proof["profile_sha256"] is None
            and all(s in argv for s in ("-Werror=backend-plugin", "-Werror=profile-instr-unprofiled",
                                        "-Werror=profile-instr-out-of-date")), "严格模式须沿用原计数和诊断")
    protect(locks, flags[0].split("=", 1)[1], PROFILE_SHA)
    if arm == "stock":
        require(proof["normalized_stock_match"] is True, "原算法与正式程序的规范化映像不同")
    if arm == "candidate":
        require(argv.count("-ivfsoverlay") == 1, "候选缺少唯一的 C++ 源码覆盖")
        overlay = protect(locks, argv[argv.index("-ivfsoverlay") + 1], proof["overlay_sha256"])
        roots = read(overlay)["roots"]
        require(len(roots) == 1 and Path(roots[0]["name"]).resolve() == HEADER,
                "候选覆盖了联立求解头以外的源文件")
        source = protect(locks, roots[0]["external-contents"], proof["candidate_source_sha256"])
        require(source == EXPERIMENT / "source/ipm_coupled.hpp" and proof["candidate_source_sha256"] == TRIAL_SHA,
                "候选头路径或内容与原隔离程序不符")
    else:
        require("-ivfsoverlay" not in argv and proof["candidate_source_sha256"] is None,
                "原算法混入候选源文件")
    return path, proof


def schedule(jobs, executables):
    result = []
    for start in range(0, len(jobs), 3):
        group = deepcopy(jobs[start:start + 3])
        pair = tuple(group[0]["entry"][name] for name in ("model_index", "repetition"))
        require({job["arm"] for job in group} == {"baseline", "candidate", "highs"}
                and all(tuple(job["entry"][name] for name in ("model_index", "repetition")) == pair
                        for job in group), "原三臂批次不完整")
        position = next(i for i, job in enumerate(group) if job["arm"] == "candidate")
        stock = deepcopy(group[position])
        stock["arm"] = "stock"
        group.insert(position + sum(pair) % 2, stock)
        for i, job in enumerate(group):
            job["entry"]["command"][0] = executables[job["arm"]]
            job["entry"]["position_in_pair"] = i
        result.extend(group)
    return result


def make_plan(mode="strict", build_digest=None):
    require(mode == "strict" and build_digest is None, "本轮两份严格构建凭证已锁定")
    early, engine, _, comparator, locks = previous.sibling.base.context()
    for path, digest in PINS.items():
        protect(locks, path, digest)
    parent, run, replay = (read(ARCHIVED / name) for name in ("plan.json", "run-proof.json", "replay-proof.json"))
    require(early["stage"] == parent["stage"] == run["stage"] == STAGE and replay["fully_identical"] is True
            and parent["round"] == run["round"] == replay["round"] == 265
            and run["plan_sha256"] == replay["plan_sha256"] == PINS[ARCHIVED / "plan.json"]
            and run["raw_sha256"] == replay["raw_sha256"] and run["processes"] == 546
            and not parent["preflight_only"] and not parent["reverse_confirmation"]
            and parent["baseline"] == early["baseline"] == str(engine.BASELINE)
            and parent["highs"] == early["highs"] == str(engine.HIGH)
            and parent["baseline_sha256"] == engine.CURRENT_SHA and parent["highs_sha256"] == engine.HIGH_SHA
            and parent["current_host_identity_sha256"] == early["current_host_identity_sha256"]
            and all(parent[key] == value for key, value in engine.RESOURCES.items()), "原固定协议或身份不同")
    for original, job in zip(early["jobs"], parent["jobs"], strict=True):
        expected = deepcopy(original)
        if job["arm"] == "candidate":
            expected["entry"]["command"][0] = parent["candidate"]
        require(expected == job and job["environment"] == {} and job["leaf_enabled"] is False
                and job["entry"]["expected_options"]["threads"] == 1, "原任务、配置或顺序不同")
    for artifact in (Path(__file__), Path(previous.report263.__file__)):
        protect(locks, artifact)
    protect(locks, parent["baseline"], engine.CURRENT_SHA)
    protect(locks, parent["highs"], engine.HIGH_SHA)
    plan = {key: parent[key] for key in (*engine.RESOURCES, "repo", "validation_protocol", "baseline",
                                          "baseline_sha256", "highs", "highs_sha256",
                                          "current_host_identity_sha256")}
    proofs = []
    for arm in ("stock", "candidate"):
        path, proof = compile_receipt(locks, mode, arm, engine.CURRENT_SHA)
        proofs.append(proof)
        plan.update({arm: proof["exe"], f"{arm}_sha256": proof["exe_sha256"],
                     f"{arm}_build_proof": str(path), f"{arm}_build_proof_sha256": locks[str(path)]})
    stock, candidate = proofs
    require(stock["formal_compile_argv"] == candidate["formal_compile_argv"]
            and stock["archive"]["unchanged_member_sha256"] == candidate["archive"]["unchanged_member_sha256"]
            and stock["exe_sha256"] != candidate["exe_sha256"], "候选与对照未隔离匹配")
    plan.update(round=274, stage=STAGE, role="r274_fixed_public_matched", preflight_only=False,
                compiler_profile_mode=mode, protected=locks, schedule_parent_sha256=PINS[ARCHIVED / "plan.json"],
                profile_scope="单独重编的 IPM 对象，其余正式对象复用",
                trace_policy="候选和匹配原版、匹配原版和正式版各要求 182 对非计时结果一致。",
                jobs=schedule(parent["jobs"], {arm: plan[arm] for arm in ARMS}))
    template = read(protect(locks, SCHEDULE, SCHEDULE_SHA))
    require(template["round"] == 273 and len(plan["jobs"]) == len(template["jobs"]) == 728,
            "固定四臂运行分母变化")
    for previous_job, job in zip(template["jobs"], plan["jobs"], strict=True):
        expected = deepcopy(previous_job)
        expected["entry"]["command"][0] = plan[expected["arm"]]
        require(expected == job, "四组任务顺序或参数偏离第 273 轮")
    plan.update(matched_build_sha256=build_digest, schedule_reference_sha256=SCHEDULE_SHA)
    for job in plan["jobs"]:
        engine.p.check_command(job["entry"])
    engine.p.check_protected(plan)
    return plan, engine, comparator


def mapped_arm(arm):
    return "candidate" if arm == "stock" else arm


def capture(plan, engine, path, output):
    require(not output.exists() and not any(
            name.upper().startswith(("SOLVER_NORMAL_", "SOLVER_AAT_UPDATE_OBSERVATION_", "SOLVER_R", "SOLVER_V"))
            or name.upper() == "LLVM_PROFILE_FILE" for name in os.environ), "捕获目录已存在，或已有额外运行开关")
    raw = output / "runs.jsonl"
    plan_digest = sha(path)
    worker = engine.old.imported(engine.WORKER, "r274_frozen_lp_worker")
    validator = engine.p.load_validator(plan)
    with engine.share().hold_readonly([path, *(plan[arm] for arm in ARMS)]):
        engine.p.check_protected(plan)
        output.mkdir(parents=True, exist_ok=False)
        with raw.open("x", encoding="utf-8", newline="\n") as stream:
            for index, job in enumerate(plan["jobs"]):
                with engine.child_launch(engine.p, job["entry"]["command"],
                                         mapped_arm(job["arm"]), job["environment"]) as actual:
                    row = worker.execute(job, plan, index, validator, engine.p)
                row["actual_child_environment"] = actual
                stream.write(json.dumps(row, ensure_ascii=False, allow_nan=False) + "\n")
                stream.flush()
                if (index + 1) % 60 == 0 or index + 1 == len(plan["jobs"]):
                    print(f"{index + 1}/{len(plan['jobs'])}", flush=True)
            os.fsync(stream.fileno())
        engine.p.check_protected(plan)
        require(sha(path) == plan_digest, "计时期间冻结计划变化")
    save(output / "run-proof.json", {
        "round": 274, "stage": STAGE, "process_token": TOKEN, "plan_sha256": plan_digest, "raw_sha256": sha(raw),
        "raw_path": str(raw), "processes": len(plan["jobs"]), "compiler_profile_mode": plan["compiler_profile_mode"],
        "image_sha256": {arm: plan[f"{arm}_sha256"] for arm in ARMS},
    })


def effect_table(rows, plan, arms):
    comparisons = {f"{trial}/{control}": {} for trial, control in EFFECTS}
    shift, draws = plan["sgm_shift"], plan["bootstrap_draws"]
    for name, field in scoring.METRICS.items():
        samples = {arm: [statistics.fmean(scoring.log_cost(rows[arm, model, repeat][field], shift)
                                         for repeat in range(plan["repeats"]))
                         for model in range(plan["model_count"])] for arm in ARMS}
        total = {arm: scoring.shifted_average(values, shift) for arm, values in samples.items()}
        for arm, value in total.items():
            arms[arm][f"{name}_sgm10_seconds"] = value
        bands = {pair: ([], []) for pair in EFFECTS}
        rng = random.Random(plan["bootstrap_seed"])
        population = range(plan["model_count"])
        for _ in range(draws):
            indices = rng.choices(population, k=len(population))
            values = {arm: scoring.shifted_average((logs[i] for i in indices), shift)
                      for arm, logs in samples.items()}
            for (trial, control), (ordinary, shifted) in bands.items():
                ordinary.append(values[trial] / values[control])
                shifted.append((shift + values[trial]) / (shift + values[control]))
        lo, hi = math.ceil(.025 * draws) - 1, math.ceil(.975 * draws) - 1
        for (trial, control), (ordinary, shifted) in bands.items():
            ordinary.sort()
            shifted.sort()
            comparisons[f"{trial}/{control}"][name] = {
                "percent_change": 100 * (total[trial] / total[control] - 1),
                "ratio_ci95": [ordinary[lo], ordinary[hi]],
                "shifted_cost_ratio_ci95": [shifted[lo], shifted[hi]],
            }
    return comparisons


def subtract(left, right):
    return left - right if type(left) in (float, int) and type(right) in (float, int) else None


def diagnostic_delta(trial, stock):
    result = {"raw_wall_seconds": subtract(trial["elapsed_wall_seconds"], stock["elapsed_wall_seconds"]),
              "numerical_seconds": subtract(trial["numerical_seconds"], stock["numerical_seconds"])}
    left, right = trial["report"] or {}, stock["report"] or {}
    for key in COUNTERS:
        result[key] = subtract(left.get(key), right.get(key))
    for section, names in SECTIONS.items():
        for key in names:
            result[key] = subtract((left.get(section) or {}).get(key), (right.get(section) or {}).get(key))
    a, b = trial["crossover_marker"] or {}, stock["crossover_marker"] or {}
    result["crossover_adopted"] = subtract(int(a["adopted"]), int(b["adopted"])) if "adopted" in a and "adopted" in b else None
    for key in ("attempted", "started", "completed", "gate_checks"):
        result[f"crossover_{key}"] = subtract(a.get(key), b.get(key))
    return result


def summarize(rows, plan, engine, comparator):
    validator = engine.p.load_validator(plan)
    checker = SimpleNamespace(p=engine.p,
        expected_child_environment=lambda arm: engine.expected_child_environment(mapped_arm(arm)))
    keyed = {}
    for index, (row, job) in enumerate(zip(rows, plan["jobs"], strict=True)):
        key = previous.verify_run_row(row, job, plan, index, checker, validator)
        require(key not in keyed, f"重复的公开记录 {key}")
        keyed[key] = row
    indices = tuple(product(range(plan["model_count"]), range(plan["repeats"])))
    require(set(keyed) == {(arm, *pair) for arm in ARMS for pair in indices}, "有遗漏的固定公开任务")
    arms = {}
    for arm in ARMS:
        group = [keyed[arm, *pair] for pair in indices]
        fails = [{"model_index": row["model_index"], "repetition": row["repetition"], "input": row["input"],
                  "quality_failure": row["quality_failure"], "status": row["status"],
                  "classification": row["classification"], "error": row["error"],
                  "raw_run_index": row["run_index"]} for row in group if not row["quality_pass"]]
        arms[arm] = {"runs": len(group), "quality": sum(x["quality_pass"] for x in group),
                     "valid": sum(x["valid_process"] for x in group),
                     "configuration_matches": sum(x["configuration_matches"] for x in group),
                     "failure_counts": dict(Counter(x["quality_failure"] for x in fails)), "failures": fails}
    comparisons = effect_table(keyed, plan, arms)
    pairs, stock_official_differences, candidate_stock_differences = [], [], []
    for model, repeat in indices:
        trial, stock, official = (keyed[arm, model, repeat] for arm in ("candidate", "stock", "baseline"))
        differences = previous.trace_differences(stock, official, engine, comparator)
        if differences:
            stock_official_differences.append({"model_index": model, "repetition": repeat, "fields": differences})
        trial_differences = previous.trace_differences(trial, stock, engine, comparator)
        if trial_differences:
            candidate_stock_differences.append({"model_index": model, "repetition": repeat,
                                                "fields": trial_differences})
        pairs.append({"model_index": model, "repetition": repeat, "input": trial["input"],
                      "candidate_stock_exact": not trial_differences, "stock_official_exact": not differences,
                      "both_quality_pass": bool(trial["quality_pass"] and stock["quality_pass"]),
                      "delta": diagnostic_delta(trial, stock)})
    counters = {}
    for key in pairs[0]["delta"]:
        differences = [item["delta"][key] for item in pairs
                       if item["both_quality_pass"] and item["delta"][key] is not None]
        counters[key] = {"comparable_runs": len(differences), "total": sum(differences),
                         "lower": sum(x < 0 for x in differences), "equal": sum(x == 0 for x in differences),
                         "higher": sum(x > 0 for x in differences)}
    wall = comparisons["candidate/stock"]["wall"]
    exact = len(indices) == 182 and not stock_official_differences and not candidate_stock_differences
    all_quality = all(a["quality"] == a["valid"] == a["runs"] for a in arms.values())
    speed = wall["percent_change"] < 0 and wall["ratio_ci95"][-1] <= 1
    return {
        "round": 274, "stage": STAGE, "role": plan["role"], "compiler_profile_mode": plan["compiler_profile_mode"],
        "processes": len(rows), "arms": arms, "model_count": plan["model_count"], "repeats": plan["repeats"],
        "threads": plan["threads"], "sgm_shift_seconds": plan["sgm_shift"], "comparisons": comparisons,
        "matched_candidate_minus_stock": counters, "matched_pairs": pairs,
        "candidate_stock_exact_pairs": len(indices) - len(candidate_stock_differences),
        "candidate_stock_trace_differences": candidate_stock_differences,
        "non_time_gate_pass": exact,
        "stock_official_exact_pairs": len(indices) - len(stock_official_differences),
        "stock_official_trace_differences": stock_official_differences,
        "all_quality_pass": all_quality, "matched_speed_supported": speed,
        "eligible_for_confirmation": bool(all_quality and exact and speed and plan["compiler_profile_mode"] == "strict"),
        "default_adopted": False, "final_stage_parity": False,
    }


def report_text(value):
    batch = "反序复验" if value["stage"] == "full_lp_confirmation" else "首批"
    lines = [f"# 第 274 轮固定单线程公开 LP 对照（{batch}）", "",
             f"构建模式为 {value['compiler_profile_mode']}。91 个公开 LP 各重复两次。"
             "四组均使用 1 线程、5 秒数值预算、35 秒墙钟时限和相同的原模型质量验收。"
             "SGM10 的平移量为 10 秒，表格显示单位为毫秒。", "",
             "| 程序 | 达标 | 墙钟 SGM10（毫秒） | 数值 SGM10（毫秒） |",
             "| --- | ---: | ---: | ---: |"]
    for arm, item in value["arms"].items():
        lines.append(f"| {LABELS[arm]} | {item['quality']}/{item['runs']} | "
                     f"{1000*item['wall_sgm10_seconds']:.3f} | {1000*item['numerical_sgm10_seconds']:.3f} |")
    lines += ["", "| 配对 | 墙钟变化 | 墙钟比值 95% 区间 | 数值变化 |",
              "| --- | ---: | ---: | ---: |"]
    for (a, b), effects in zip(EFFECTS, value["comparisons"].values(), strict=True):
        bounds = effects["wall"]["ratio_ci95"]
        lines.append(f"| {LABELS[a]} / {LABELS[b]} | {effects['wall']['percent_change']:+.3f}% | "
                     f"[{bounds[0]:.6f}, {bounds[1]:.6f}] | {effects['numerical']['percent_change']:+.3f}% |")
    gate = "通过" if value["eligible_for_confirmation"] else "未通过"
    lines += ["", f"候选与匹配原版有 {value['candidate_stock_exact_pairs']}/182 对非计时结果一致，"
              f"匹配原版与正式版有 {value['stock_official_exact_pairs']}/182 对一致。"
              f"本批{gate}预先登记的质量、非计时一致性及速度联合要求。"]
    if not value["non_time_gate_pass"]:
        lines += ["", "逐对非计时差异见 summary.json。"]
    lines += ["", "候选相对同构建原算法的计数变化以两臂均通过质量门的配对汇总。", "",
              "| 计数 | 候选减原算法合计 | 减少 / 相同 / 增加 |", "| --- | ---: | ---: |"]
    for key in COUNTERS:
        item = value["matched_candidate_minus_stock"][key]
        lines.append(f"| {key} | {item['total']} | {item['lower']} / {item['equal']} / {item['higher']} |")
    if not value["all_quality_pass"]:
        lines += ["", "失败记录索引和原判定见 summary.json，原标准输出和错误保存在 runs.jsonl。"]
    return "\n".join(lines) + "\n"


def analyze(action, plan, engine, comparator, path, output):
    raw, captured = output / "runs.jsonl", output / "run-proof.json"
    summary, analyzed = output / "summary.json", output / "analysis-proof.json"
    held = [path, raw, captured, *(plan[arm] for arm in ARMS)]
    if action == "verify":
        held.extend([summary, analyzed])
    with engine.share().hold_readonly(held):
        first = read(captured)
        plan_hash, raw_hash = sha(path), sha(raw)
        require(first["round"] == 274 and first["stage"] == STAGE and first["process_token"] != TOKEN
                and first["plan_sha256"] == plan_hash and first["raw_sha256"] == raw_hash
                and first["raw_path"] == str(raw) and first["processes"] == len(plan["jobs"])
                and first["compiler_profile_mode"] == plan["compiler_profile_mode"]
                and first["image_sha256"] == {arm: plan[f"{arm}_sha256"] for arm in ARMS}, "计时捕获凭据不同")
        with raw.open(encoding="utf-8") as stream:
            rows = [engine.p.benchmark.strict_json(line) for line in stream]
        value = summarize(rows, plan, engine, comparator)
        value.update(plan_sha256=plan_hash, raw_sha256=raw_hash)
        proof = {"round": 274, "process_token": TOKEN, "run_token": first["process_token"],
                 "plan_sha256": plan_hash, "raw_sha256": raw_hash, "run_proof_sha256": sha(captured)}
        if action == "analyze":
            save(summary, value)
            save(analyzed, {**proof, "summary_sha256": sha(summary)})
        else:
            analysis = read(analyzed)
            require(engine.identical(value, read(summary)) and analysis["summary_sha256"] == sha(summary)
                    and all(analysis[key] == digest for key, digest in proof.items() if key != "process_token")
                    and len({analysis["process_token"], first["process_token"], TOKEN}) == 3, "离线回放和原分析不同")
            report = output / "report.md"
            with report.open("x", encoding="utf-8", newline="\n") as stream:
                stream.write(report_text(value))
            save(output / "replay-proof.json", {**proof, "fully_identical": True, "summary_sha256": sha(summary),
                 "analysis_proof_sha256": sha(analyzed), "report_sha256": sha(report)})
    print(json.dumps({"action": action, "arms": value["arms"], "comparisons": value["comparisons"],
                      "eligible_for_confirmation": value["eligible_for_confirmation"]}, ensure_ascii=False), flush=True)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("action", choices=("freeze", "check", "run", "analyze", "verify"))
    parser.add_argument("--mode", choices=("strict",), default="strict")
    parser.add_argument("--sha")
    args = parser.parse_args()
    path, output = HERE / f"{args.mode}.json", HERE / f"{args.mode}-run"
    plan, engine, comparator = make_plan(args.mode)
    if args.action == "freeze":
        save(path, plan)
        print(sha(path), flush=True)
        return
    require(args.sha and sha(path) == args.sha and engine.identical(read(path), plan), "冻结计划无法重建")
    if args.action == "check":
        print(f"已核对 {len(plan['jobs'])} 条单线程固定任务。", flush=True)
    elif args.action == "run":
        capture(plan, engine, path, output)
    else:
        analyze(args.action, plan, engine, comparator, path, output)


if __name__ == "__main__":
    main()
