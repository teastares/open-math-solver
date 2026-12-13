"""对照第 278 轮 正规方程回代窄化结果复用与匹配重训原版，按固定公开 LP 协议独立捕获和复算。"""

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
SCHEDULE = ROOT / ".tools/solver-r276-20261213/public/fresh-use.json"
REFERENCE = SCHEDULE.parent / "fresh-use-run"
REFERENCE_RAW = REFERENCE / "runs.jsonl"
REFERENCE_REPLAY = REFERENCE / "replay-proof.json"
REFERENCE_RAW_SHA = "2cc7a498a9f885c7a75098858f3ae2dcc6af1334ecc3cf04e88de4384b95d9ca"
REFERENCE_REPLAY_SHA = "a7b3290b4008a2c637e34827f276ee5fc787ed5e393b0a92fdaf88078f98413d"
REFERENCE_CANDIDATE_SHA = "c8ebf749780d60aa3d7fd9233c24ac8784bdb5f5a994e5631036d08c8a2b6020"
WEAK_DIAGNOSTIC = "-no-pgo-warn-mismatch-comdat-weak=false"
RELEASE = ROOT / "build/release"
NORMAL = ROOT / "src/normal_cholesky.cpp"
NORMAL_SHA = "18e76998ff91798de00c2108deb7388880a3a06adda826eea9d338e3e00f5007"
NORMAL_OBJECT = RELEASE / "CMakeFiles/solver_normal_cholesky.dir/src/normal_cholesky.cpp.obj"
NORMAL_ARCHIVE = "libsolver_normal_cholesky.a"
IPM_OBJECT = RELEASE / "CMakeFiles/solver_ipm_shared.dir/src/ipm.cpp.obj"
IPM_OBJECT_SHA = "a74461e191381e053daa958921dded556172844dd498fcbd4d0354f35317530a"
IPM_ARCHIVE = RELEASE / "libsolver_ipm.a"
IPM_ARCHIVE_SHA = "56d7b739ff88fcea9702534095e189c42be9cfdcfaa973726361809698f013e5"
PRIOR_BUILD = SCHEDULE.parents[1] / "fresh-candidate/proof.json"
PRIOR_BUILD_SHA = "e2cd5d5ef6dad7d843a9249361dbc802adf585fd0aae0d6f0211e3d251521c51"
TRIAL_SHA = "f1b3b09a3146e52724b4f6500b260b857e7c3d7aba3ca9686de243139859b4bb"
BUILDER_SHA = "ba76c0d7da186232334b3b30a04a69640aa978814b1ce997eb244d5710c21ff6"
SCHEDULE_SHA = "15462f2e0d1030f7ddbcd05de32fe741818ea10a8831aaf99b51e502bc0219a3"
TRAIN_SHA = "bfadc4c9d3cf476cfdb7bc9cd33d60f7a822055b7de2529a27088d96448dcb21"
PROFILE_SHA = "b4dcfc411f377c01b79bd34422c4a6d15321cc0de085f8f2d2da4b81c5487931"
BUILD_PROOFS = {
    "stock": "cda7808e3a876ad6ee2cae0e74fe5777c3ee9ea51d929af42e9066b50c20360d",
    "candidate": "ad29899be776331c76c3e1d6c840c40c6ed8ce435eb6b3531e2efa213a744fec",
}
GENERATE_PROOFS = {
    "stock": "445f7da5f5ea8bd431eff5d02b4e6ca72744b6e5461962f0a87286b02401cc8f",
    "candidate": "fe6b66a648ac1866665417500e47e3f18de3e3297892ac09ac62c69dc208e4b3",
}
GRAPH_SHA = "68ca3bfb263be248af39a75a32b3f74c017886430e196aa037804cf8a821d270"
FORMAL_OBJECT_SHA = "2c89c8a75cce6ca7b8a5c668e18859f76d1e1be7181056ffbc06b5d51a2061fa"
ARMS = ("baseline", "stock", "candidate", "highs")
EFFECTS = (("candidate", "stock"), ("candidate", "baseline"), ("candidate", "highs"),
           ("baseline", "highs"), ("stock", "baseline"))
LABELS = {"baseline": "正式 C++ R230", "stock": "匹配重训原版",
          "candidate": "正规方程回代窄化结果复用候选", "highs": "HiGHS 1.15.1"}
REPORT_COUNTERS = (
    "ipm_iterations", "ipm_factorizations", "ipm_unshifted_factorizations",
    "ipm_homogeneous_constant_solves", "ipm_homogeneous_direction_solves",
    "ipm_refinement_steps", "ipm_homogeneous_scaled_refinement_steps",
    "ipm_homogeneous_scaled_products", "ipm_homogeneous_scaled_inexact_returns",
    "ipm_direction_retries", "ipm_structural_fallbacks", "simplex_iterations",
)
# 联立 Newton 的 FGMRES 计数来自 V100_COUPLED。常规加权 Krylov 路径有另一套报告字段。
COUPLED_COUNTERS = (
    "constant_calls_completed", "directions_completed", "cycles_started", "krylov_completed",
    "preconditioner_completed", "products_completed", "true_checks_completed",
    "initial_forcing_checks", "initial_forcing_returns", "candidate_forcing_checks", "candidate_forcing_returns",
)
COUNTERS = REPORT_COUNTERS + tuple("coupled_" + name for name in COUPLED_COUNTERS)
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
spec = spec_from_file_location("r278_pinned_protocol", PREVIOUS)
previous = module_from_spec(spec)
spec.loader.exec_module(previous)
require, read, save, protect = previous.require, previous.read, previous.save, previous.protect
scoring = previous.report263


def check_link(locks, proof):
    """逐位置比对第 276 轮实际链接，防止直接对象和归档中混入不同的 IPM 实现。"""
    prior = read(protect(locks, PRIOR_BUILD, PRIOR_BUILD_SHA))
    require(prior["round"] == 276 and prior["arm"] == "candidate" and prior["mode"] == "fresh-use"
            and prior["passed"] is True and prior["exe_sha256"] == REFERENCE_CANDIDATE_SHA,
            "历史程序的实际 IPM 构建来源不符")
    old_ipm = protect(locks, prior["object"], prior["object_sha256"])
    old_lib = protect(locks, prior["archive"]["path"], prior["archive"]["sha256"])
    stock_ipm = protect(locks, IPM_OBJECT, IPM_OBJECT_SHA)
    stock_lib = protect(locks, IPM_ARCHIVE, IPM_ARCHIVE_SHA)
    combined = proof["arm"] == "candidate" and proof["mode"] == "fresh-use"
    ipm, lib = (old_ipm, old_lib) if combined else (stock_ipm, stock_lib)
    directory = Path(proof["exe"]).parent
    normal = protect(locks, proof["archive"]["path"], proof["archive"]["sha256"])
    require(normal == directory / NORMAL_ARCHIVE and proof["archive"]["members"] == ["normal_cholesky.cpp.obj"],
            "Normal 归档的路径或成员不同")
    old = prior["link_argv"]
    require(old.count(str(old_ipm)) == old.count(str(old_lib)) == 1 and old.count(NORMAL_ARCHIVE) == 2,
            "历史链接缺少直接 IPM 对象、IPM 归档或双处 Normal 归档")
    replacements = {str(old_ipm): ipm, str(old_lib): lib, NORMAL_ARCHIVE: normal, prior["exe"]: Path(proof["exe"])}
    current = proof["link_argv"]
    if proof["mode"] == "generate":
        require(current[-1] == "-fprofile-generate", "训练程序缺少计数生成链接选项")
        current = current[:-1]
    for arg, actual in zip(old, current, strict=True):
        if arg in replacements:
            require((RELEASE / actual).resolve() == replacements[arg], f"链接输入或程序变化 {actual}")
        elif arg.startswith("-Wl,-Map,"):
            require(actual == "-Wl,-Map," + proof["link_map"], "链接映射路径不符")
        elif arg.startswith("-Wl,--out-implib,"):
            require(actual == "-Wl,--out-implib," + str(directory / "solver.dll.a"), "链接导入库路径不符")
        else:
            require(actual == arg, f"非目标链接参数改变 {actual}")


def paired_training(locks, arm, generated, training):
    """两臂的训练只切换 Normal，由同一份插桩 IPM 提供完整的回调目标。"""
    index = read(protect(locks, EXPERIMENT / "paired-generation.json",
                         "9b659cb3b79793ae721d61cf2cddfb512ebee14191ee32362126c58f7d2b1bb7"))
    protect(locks, EXPERIMENT / "paired_generate.py", index["script_sha256"])
    prior = read(protect(locks, SCHEDULE.parents[1] / "generate-stock/proof.json", index["ipm_generation_sha256"]))
    require(prior["arm"] == "stock" and prior["round"] == 276 and prior["passed"] is True
            and prior["mode"] == "generate", "两臂训练共用的原 IPM 插桩对象身份不同")
    first = index["first"][arm]
    original = EXPERIMENT / f"training-{arm}"
    protect(locks, original / "runs.jsonl", first["log_sha256"])
    protect(locks, original / "generated.profdata", first["generated_sha256"])
    directory = EXPERIMENT / f"paired-generate-{arm}"
    path = protect(locks, directory / "proof.json", first["paired_build_sha256"])
    paired = read(path)
    require(Path(training["isolated_build_proof"]) == path
            and training["isolated_build_sha256"] == first["paired_build_sha256"]
            and all(paired[key] == generated[key] for key in (
                "round", "arm", "mode", "passed", "object", "object_sha256", "compile_argv", "archive",
                "candidate_source_sha256", "overlay_sha256")),
            "两臂回调训练未复用各自原有的 Normal 插桩对象")
    for name, digest in paired["locked_inputs"].items():
        protect(locks, name, digest)
    for key in ("exe", "link_map"):
        require(protect(locks, paired[key], paired[key + "_sha256"]).parent == directory, "训练链接原件越界")
    protect(locks, generated["object"], generated["object_sha256"])
    substitutions = {
        IPM_OBJECT.relative_to(RELEASE).as_posix(): str(protect(locks, prior["object"], prior["object_sha256"])),
        IPM_ARCHIVE.name: str(protect(locks, prior["archive"]["path"], prior["archive"]["sha256"])),
        generated["exe"]: paired["exe"],
        "-Wl,-Map," + generated["link_map"]: "-Wl,-Map," + paired["link_map"],
        "-Wl,--out-implib," + str(Path(generated["exe"]).parent / "solver.dll.a"):
            "-Wl,--out-implib," + str(directory / "solver.dll.a"),
    }
    require([substitutions.get(a, a) for a in generated["link_argv"]] == paired["link_argv"],
            "共同插桩训练的链接变化超出原 IPM 和输出路径")
    folder = EXPERIMENT / f"paired-training-{arm}"
    pins = {"stock": "bb881d48cb4f3d47212e3f9a51e30611572ce74b982c1793bbacfd41f5aa1d10",
            "candidate": "4bc15ea562ba8aeda6a4b2ff93f682c8703534f956c2e516bd9609f849b80740"}
    capture = read(protect(locks, folder / "capture.json", pins[arm]))
    protect(locks, EXPERIMENT / "paired_capture.py", capture["script_sha256"])
    logs = protect(locks, folder / "runs.jsonl", capture["logs"])
    protect(locks, folder / "generated.profdata", capture["generated_sha256"])
    require(capture["profiles"] == training["per_model_profile_sha256"]
            and capture["generated_sha256"] == training["generated_profile_sha256"]
            and capture["logs"] == training["training_raw_sha256"], "配对训练的原始记录、合并产物或逐题计数不符")
    tasks = read(training["training_plan"])["jobs"]
    with logs.open(encoding="utf-8") as stream:
        for i, (line, task) in enumerate(zip(stream, tasks, strict=True)):
            record = json.loads(line)
            raw = f"{i:02d}.profraw"
            require(record["arm"] == arm and record["index"] == i and record["status"] == "optimal"
                    and record["returncode"] == 0 and record["model_sha256"] == task["sha256"]
                    and record["argv"] == [paired["exe"], *task["command"][1:]]
                    and record["profile_sha256"] == capture["profiles"][raw],
                    "独立合成题的实际目标、参数或采样不同")
            protect(locks, folder / raw, record["profile_sha256"])


def compile_receipt(locks, mode, arm, formal_sha):
    require(mode == "fresh-use", "计时须使用已核验的匹配剖面")
    directory = EXPERIMENT / f"fresh-{arm}"
    path = protect(locks, directory / "proof.json")
    proof = read(path)
    require(proof["round"] == 278 and proof["role"] == "isolated_normal_relink"
            and proof["arm"] == arm and proof["mode"] == mode
            and proof["passed"] is True and proof["timed"] is False and proof["compile_returncode"] == 0
            and (proof["formal_source_count"], proof["formal_release_count"]) == (159, 5)
            and proof["formal_sha256"] == formal_sha and proof["formal_graph_sha256"] == GRAPH_SHA
            and proof["formal_object_sha256"] == FORMAL_OBJECT_SHA, f"构建凭据不匹配 {path}")
    protect(locks, NORMAL_OBJECT, FORMAL_OBJECT_SHA)
    require(proof["locked_inputs"][str(EXPERIMENT / "build_isolated.py")] == BUILDER_SHA
            and proof["original_normal_sha256"] == proof["locked_inputs"][str(NORMAL)] == NORMAL_SHA,
            "正式 Normal 源文件身份不符")
    for field in ("exe", "object", "deps", "link_map"):
        artifact = protect(locks, proof[field], proof[f"{field}_sha256"])
        require(artifact.parent == directory, f"构建原件不属于该臂 {artifact}")
    require(Path(proof["exe"]) == directory / "solver-r278.exe", "程序文件名不同")
    protect(locks, directory / "compile.log", proof["compile_log_sha256"])
    check_link(locks, proof)
    for item, digest in proof["locked_inputs"].items():
        protect(locks, item, digest)
    argv = proof["compile_argv"]
    flags = tuple(flag for flag in argv if flag.startswith("-fprofile-use="))
    require(len(flags) == 1 and all(s in argv for s in (
        "-Werror=backend-plugin", "-Werror=profile-instr-unprofiled", "-Werror=profile-instr-out-of-date")),
        "必须使用且严格检查唯一 PGO 剖面")
    require(argv.count("-mllvm") == 1 and argv.count(WEAK_DIAGNOSTIC) == 1
            and argv[argv.index("-mllvm") + 1] == WEAK_DIAGNOSTIC
            and sum("pgo-warn-mismatch-comdat-weak" in arg for arg in argv) == 1,
            "重训计分须显式开启 LLVM 模板弱链接计数失配诊断")
    profile = protect(locks, proof["profile_path"], proof["profile_sha256"])
    require(Path(flags[0].split("=", 1)[1]).resolve() == profile == EXPERIMENT / f"training-{arm}/solver.profdata",
            "重训未绑定对应编译臂的实际计数")
    if arm == "candidate":
        require(argv.count("-ivfsoverlay") == 1, "候选缺少唯一的 C++ 源码覆盖")
        overlay = protect(locks, argv[argv.index("-ivfsoverlay") + 1], proof["overlay_sha256"])
        roots = read(overlay)["roots"]
        require(overlay == EXPERIMENT / "source/overlay.json" and len(roots) == 1
                and Path(roots[0]["name"]).resolve() == NORMAL, "候选覆盖了 Normal 以外的源文件")
        source = protect(locks, roots[0]["external-contents"], proof["candidate_source_sha256"])
        require(source == EXPERIMENT / "source/normal_cholesky.cpp" and proof["candidate_source_sha256"] == TRIAL_SHA,
                "候选源路径或内容与原隔离程序不符")
    else:
        require("-ivfsoverlay" not in argv and proof["candidate_source_sha256"] is proof["overlay_sha256"] is None
                and proof["profile_sha256"] != PROFILE_SHA, "匹配原版混入候选源码或未重新采集剖面")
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


def make_plan(mode="fresh-use", build_digest=None):
    require(mode == "fresh-use" and bool(build_digest),
            "重训模式必须单独锁定匹配构建证明")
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
    require(build_digest and len(build_digest) == 64, "重训模式必须绑定匹配构建证明")
    require(build_digest == "744633d9f3752fc49c0642bdb415a702b057395869eb6558af52f15297ab6326",
            "未使用本轮共同插桩训练并独立重建的两臂")
    receipt = read(protect(locks, EXPERIMENT / "matched-build-proof.json", build_digest))
    delta = read(protect(locks, EXPERIMENT / "stock-training-delta.json",
                         "2d41df4e28a700034927d4d71306c43ac0ddbe8439b57b0ac03da6c20d39d644"))
    require(delta["round"] == 278 and delta["matching_indirect_calls"] is True
            and delta["hash"] == 996187044235684826 and len(delta["pairs"]) == 3
            and all(sum(d["original"]) == sum(d["paired"]) for d in delta["pairs"]),
            "回调目标、原控制流或三对计数守恒关系不符")
    protect(locks, EXPERIMENT / "refresh_matched.py", receipt["refresh_script_sha256"])
    protect(locks, EXPERIMENT / "build_isolated.py", receipt["build_script_sha256"])
    require(receipt["training_plan_sha256"] == TRAIN_SHA and receipt["original_profile_sha256"] == PROFILE_SHA and
            receipt["build_script_sha256"] == BUILDER_SHA and
            receipt["disjoint_public_plan_sha256"] == PINS[ARCHIVED / "plan.json"],
            "训练计划与既定的合成数据或公开集不同")
    require(receipt["round"] == 278 and receipt["passed"] is True
            and receipt["refreshed_stock_matches_formal_pe_normalized"] is False
            and receipt["official_sha256"] == engine.CURRENT_SHA
            and all(arm in receipt["training_proofs"] for arm in ("stock", "candidate")),
            "相同训练条件的构建凭据不同")
    # 原剖面的严格编译诊断与合成训练记录必须共同指向同一处回代定义。
    require(receipt["role"] == "matched_isolated_pgo_builds"
            and Path(receipt["strict_diagnostic"]["path"]) == EXPERIMENT / "strict-candidate/proof.json"
            and receipt["strict_diagnostic"]["sha256"] == BUILD_PROOFS["candidate"],
            "匹配证明中的严格诊断源不同")
    cfg = receipt["generated_cfg_changes"]
    worker = ("_ZNK6solver6detail14NormalCholesky4Impl12solve_workerILb1EEEbRKNS0_16NormalSolveInput"
              "ENSt3__14spanIdLy18446744073709551615EEERKNS7_8functionIFvvEEEb")
    mismatch = 970268391028702277
    require(receipt["strict_candidate_passed"] is False and receipt["strict_missing_profile"] is False
            and receipt["strict_mismatches"] == {worker: mismatch}
            and receipt["fresh_weak_warning"] == WEAK_DIAGNOSTIC
            and receipt["stock_profile_byte_identical"] is False
            and receipt["verified_stock_template_records"] == 1
            and len(cfg) == receipt["changed_function_count"] == 1 and cfg[0]["function"] == worker
            and cfg[0]["trained_hash"] != cfg[0]["formal_hash"]
            and mismatch in (cfg[0]["trained_hash"], cfg[0]["formal_hash"]),
            "合成训练与原剖面严格编译的映射回代诊断不一致")
    for arm in ("stock", "candidate"):
        directory = EXPERIMENT / f"strict-{arm}"
        strict = read(protect(locks, directory / "proof.json", BUILD_PROOFS[arm]))
        log = protect(locks, directory / "compile.log", strict["compile_log_sha256"])
        require(strict["round"] == 278 and strict["mode"] == "strict" and strict["arm"] == arm
                and strict["original_normal_sha256"] == NORMAL_SHA and WEAK_DIAGNOSTIC in strict["compile_argv"]
                and strict["candidate_source_sha256"] == (TRIAL_SHA if arm == "candidate" else None)
                and strict["passed"] is (arm == "stock"), "沿用生产剖面的诊断来源不同")
        if arm == "stock":
            require(strict["normalized_stock_match"] is True, "原版严格重建不等价")
            check_link(locks, strict)
        else:
            diagnostics = log.read_text(encoding="utf-8")
            require(strict["compile_returncode"] != 0 and diagnostics.count("error:") == 1
                    and f"(hash mismatch) {worker} Hash = {mismatch}" in diagnostics,
                    "候选沿用原剖面的实际诊断不是已登记的单一失配")
    for path, digest in receipt["fixed_inputs_sha256"].items():
        protect(locks, path, digest)
    for record in (receipt["strict_diagnostic"], *receipt["training_proofs"].values()):
        protect(locks, record["path"], record["sha256"])
    proofs = []
    for arm in ("stock", "candidate"):
        path, proof = compile_receipt(locks, mode, arm, engine.CURRENT_SHA)
        training_path = EXPERIMENT / f"paired-training-{arm}/proof.json"
        require(Path(receipt["training_proofs"][arm]["path"]) == training_path, "训练收据不属于对应编译臂")
        training = read(training_path)
        require(training["round"] == 278 and training["arm"] == arm and training["passed"] and
                training["models"] == 20 and training["synthetic_only"] and
                training["other_records_bit_identical"] and training["training_plan_sha256"] == TRAIN_SHA and
                training["profile_sha256"] == proof["profile_sha256"] and
                training["profile"] == proof["profile_path"], "训练凭据或计数不同")
        observed = [(item["function"], item["formal_hash"], item["trained_hash"]) for item in training["functions"]]
        expected = [(item["function"], item["formal_hash"],
                     item["formal_hash"] if arm == "stock" else item["trained_hash"]) for item in cfg]
        require(sorted(observed) == sorted(expected) and training["original_profile_sha256"] == PROFILE_SHA
                and len(training["per_model_profile_sha256"]) == 20,
                "合成训练与逐函数计数键变化对应关系不一致")
        protect(locks, training["training_plan"], TRAIN_SHA)
        generated = read(protect(locks, EXPERIMENT / f"generate-{arm}/proof.json", GENERATE_PROOFS[arm]))
        require(generated["round"] == 278 and generated["mode"] == "generate" and generated["passed"] is True
                and generated["arm"] == arm and generated["original_normal_sha256"] == NORMAL_SHA
                and generated["candidate_source_sha256"] == proof["candidate_source_sha256"]
                and generated["overlay_sha256"] == proof["overlay_sha256"], "计数来源未绑定同一隔离 Normal 源")
        protect(locks, generated["exe"], generated["exe_sha256"])
        check_link(locks, generated)
        paired_training(locks, arm, generated, training)
        protect(locks, training_path.parent / "selected-profile.txt", training["selected_profile_sha256"])
        require(training["records"] == 1470 and training["unchanged_other_records"] == 1469
                and training["target_record_exact_original"] is False and training["formal_counters"] == 267
                and training["trained_counters"] == (267 if arm == "stock" else 247)
                and training["formal_hash"] == delta["hash"], "未选记录、重训原版或候选的计数结构变化")
        arm_identity = receipt["builds"][arm]
        require(Path(arm_identity["path"]) == path and arm_identity["sha256"] == locks[str(path)]
                and arm_identity["exe"] == proof["exe"] and arm_identity["exe_sha256"] == proof["exe_sha256"],
                f"匹配汇总与实际构建身份不同 {arm}")
        proofs.append(proof)
        plan.update({arm: proof["exe"], f"{arm}_sha256": proof["exe_sha256"],
                     f"{arm}_build_proof": str(path), f"{arm}_build_proof_sha256": locks[str(path)]})
    stock, candidate = proofs
    require(stock["formal_compile_argv"] == candidate["formal_compile_argv"]
            and stock["archive"]["unchanged_member_sha256"] == candidate["archive"]["unchanged_member_sha256"] == {}
            and stock["object_sha256"] != candidate["object_sha256"]
            and stock["exe_sha256"] != candidate["exe_sha256"], "候选与对照未隔离匹配")
    plan.update(strict_stock_pe_match=True, refreshed_stock_pe_match=False, stock_profile_byte_identical=False,
                stock_training_difference=delta,
                speed_requirement="相对匹配重训原版端到端更快且区间上限不超过 1，相对正式版区间上限也不超过 1")
    plan.update(round=278, stage=STAGE, role="r278_fixed_public_matched", preflight_only=False,
                compiler_profile_mode=mode, protected=locks, schedule_parent_sha256=PINS[ARCHIVED / "plan.json"],
                profile_scope="只重训 Normal 对象。原版使用正式 IPM，组合候选复用第 276 轮原计分 IPM 对象和归档",
                trace_policy="匹配重训原版与本批正式版、组合候选与第 276 轮计分候选各要求 182 对非计时一致。跨批不比较耗时。",
                jobs=schedule(parent["jobs"], {arm: plan[arm] for arm in ARMS}))
    template = read(protect(locks, SCHEDULE, SCHEDULE_SHA))
    require(template["round"] == 276 and template["stage"] == "full_lp_primary"
            and template["compiler_profile_mode"] == "fresh-use"
            and all(plan[key] == template[key] for key in (*engine.RESOURCES, "current_host_identity_sha256",
                                                           "baseline_sha256", "highs_sha256", "validation_protocol"))
            and len(plan["jobs"]) == len(template["jobs"]) == 728,
            "固定四臂运行分母变化")
    for previous_job, job in zip(template["jobs"], plan["jobs"], strict=True):
        expected = deepcopy(previous_job)
        expected["entry"]["command"][0] = plan[expected["arm"]]
        require(expected == job, "四组任务顺序或参数偏离第 276 轮")
    bind_reference(locks, template)
    plan.update(matched_build_sha256=build_digest, schedule_reference_sha256=SCHEDULE_SHA,
                trace_reference_raw_sha256=REFERENCE_RAW_SHA,
                trace_reference_replay_sha256=REFERENCE_REPLAY_SHA,
                trace_reference_candidate_sha256=REFERENCE_CANDIDATE_SHA)
    for job in plan["jobs"]:
        engine.p.check_command(job["entry"])
    engine.p.check_protected(plan)
    return plan, engine, comparator


def bind_reference(locks, template):
    """只绑定独立复算通过的第 276 轮主批，旧计时不进入本轮排名或速度判断。"""
    proof = read(protect(locks, REFERENCE_REPLAY, REFERENCE_REPLAY_SHA))
    require(proof["fully_identical"] is True and proof["round"] == template["round"] == 276
            and proof["plan_sha256"] == SCHEDULE_SHA and proof["raw_sha256"] == REFERENCE_RAW_SHA
            and Path(template["candidate_build_proof"]) == PRIOR_BUILD
            and template["candidate_build_proof_sha256"] == PRIOR_BUILD_SHA
            and template["candidate_sha256"] == REFERENCE_CANDIDATE_SHA, "第 276 轮独立复算身份不同")
    for name, key in (("runs.jsonl", "raw"), ("summary.json", "summary"), ("run-proof.json", "run_proof"),
                      ("analysis-proof.json", "analysis_proof"), ("report.md", "report")):
        protect(locks, REFERENCE / name, proof[key + "_sha256"])
    protect(locks, template["candidate"], REFERENCE_CANDIDATE_SHA)
    captured, analysis, summary = (read(REFERENCE / name) for name in
                                    ("run-proof.json", "analysis-proof.json", "summary.json"))
    require(all(item["plan_sha256"] == SCHEDULE_SHA and item["raw_sha256"] == REFERENCE_RAW_SHA and
                item["round"] == 276 for item in (captured, analysis, summary))
            and proof["run_token"] == analysis["run_token"] == captured["process_token"]
            and len({item["process_token"] for item in (captured, analysis, proof)}) == 3
            and captured["stage"] == summary["stage"] == "full_lp_primary"
            and captured["image_sha256"]["candidate"] == REFERENCE_CANDIDATE_SHA
            and captured["processes"] == summary["processes"] == len(template["jobs"]) == 728
            and summary["arms"]["candidate"]["quality"] == summary["arms"]["candidate"]["valid"] == 182
            and summary["all_quality_pass"] is summary["non_time_gate_pass"] is True
            and summary["candidate_r275_exact_pairs"] == summary["stock_official_exact_pairs"] == 182, "第 276 轮原件及计分候选资格不符")


def historical_candidates(engine):
    """以原模型索引和重复号取出第 276 轮候选记录，核验原批全部 728 条的身份与质量。"""
    with engine.share().hold_readonly([SCHEDULE, REFERENCE_RAW, REFERENCE_REPLAY]):
        require(sha(SCHEDULE) == SCHEDULE_SHA and sha(REFERENCE_RAW) == REFERENCE_RAW_SHA
                and sha(REFERENCE_REPLAY) == REFERENCE_REPLAY_SHA, "第 276 轮历史基准文件发生变化")
        plan = read(SCHEDULE)
        validator = engine.p.load_validator(plan)
        checker = SimpleNamespace(p=engine.p,
            expected_child_environment=lambda arm: engine.expected_child_environment(mapped_arm(arm)))
        result, seen = {}, set()
        with REFERENCE_RAW.open(encoding="utf-8") as stream:
            for index, (line, job) in enumerate(zip(stream, plan["jobs"], strict=True)):
                row = engine.p.benchmark.strict_json(line)
                key = previous.verify_run_row(row, job, plan, index, checker, validator)
                require(key not in seen, "第 276 轮历史记录重复")
                seen.add(key)
                if key[0] == "candidate":
                    require(row["quality_pass"] and row["valid_process"]
                            and row["solver_sha256_before"] == REFERENCE_CANDIDATE_SHA,
                            "第 276 轮候选原件或验收身份不同")
                    result[key[1:]] = row
        require(seen == {(a, i, j) for a in ("baseline", "stock", "candidate", "highs")
                         for i in range(91) for j in range(2)} and len(result) == 182,
                "第 276 轮历史分母或配对不同")
    return result


def historical_differences(row, reference, engine, comparator):
    require(row["input"] == reference["input"] and row["model_sha256"] == reference["model_sha256"]
            and row["command"][1:] == reference["command"][1:]
            and row["actual_child_environment"] == reference["actual_child_environment"]
            and (row["model_index"], row["repetition"]) == (reference["model_index"], reference["repetition"]),
            "跨轮非计时对照的输入、环境或条件不同")
    return previous.trace_differences(row, reference, engine, comparator)


def mapped_arm(arm):
    return "candidate" if arm == "stock" else arm


def capture(plan, engine, path, output):
    require(not output.exists() and not any(
            name.upper().startswith(("SOLVER_NORMAL_", "SOLVER_AAT_UPDATE_OBSERVATION_", "SOLVER_R", "SOLVER_V"))
            or name.upper() == "LLVM_PROFILE_FILE" for name in os.environ), "捕获目录已存在，或已有额外运行开关")
    raw = output / "runs.jsonl"
    plan_digest = sha(path)
    worker = engine.old.imported(engine.WORKER, "r278_frozen_lp_worker")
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
        "round": 278, "stage": STAGE, "process_token": TOKEN, "plan_sha256": plan_digest, "raw_sha256": sha(raw),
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


def work_counts(row):
    report = row["report"] if isinstance(row["report"], dict) else {}
    marker = row["coupled_marker"]
    if not (isinstance(marker, dict) and marker.get("schema") == 3 and marker.get("enabled") is True):
        marker = {}
    counts = {name: report.get(name) for name in REPORT_COUNTERS}
    counts.update({"coupled_" + name: marker.get(name) for name in COUPLED_COUNTERS})
    # 未报告的计数保留缺失，避免把空的单纯形步数或中断记录解释为零步。
    return {key: value if type(value) is int and value >= 0 else None for key, value in counts.items()}


def diagnostic_delta(trial, stock, candidate_work, stock_work):
    result = {"raw_wall_seconds": subtract(trial["elapsed_wall_seconds"], stock["elapsed_wall_seconds"]),
              "numerical_seconds": subtract(trial["numerical_seconds"], stock["numerical_seconds"])}
    left, right = trial["report"] or {}, stock["report"] or {}
    for key in COUNTERS:
        result[key] = subtract(candidate_work[key], stock_work[key])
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
    reference = historical_candidates(engine)
    pairs, stock_official_differences, candidate_stock_differences, prior_differences = [], [], [], []
    for model, repeat in indices:
        trial, stock, official = (keyed[arm, model, repeat] for arm in ("candidate", "stock", "baseline"))
        differences = previous.trace_differences(stock, official, engine, comparator)
        if differences:
            stock_official_differences.append({"model_index": model, "repetition": repeat, "fields": differences})
        trial_differences = previous.trace_differences(trial, stock, engine, comparator)
        if trial_differences:
            candidate_stock_differences.append({"model_index": model, "repetition": repeat,
                                                "fields": trial_differences})
        prior = reference[model, repeat]
        prior_fields = historical_differences(trial, prior, engine, comparator)
        if prior_fields:
            prior_differences.append({"model_index": model, "repetition": repeat, "fields": prior_fields,
                                      "candidate_index": trial["run_index"], "r276_index": prior["run_index"]})
        candidate_work, stock_work = work_counts(trial), work_counts(stock)
        pairs.append({"model_index": model, "repetition": repeat, "input": trial["input"],
                      "candidate_work": candidate_work, "stock_work": stock_work,
                      "candidate_r276_exact": not prior_fields, "r276_index": prior["run_index"],
                      "candidate_stock_exact": not trial_differences, "stock_official_exact": not differences,
                      "both_quality_pass": bool(trial["quality_pass"] and stock["quality_pass"]),
                      "delta": diagnostic_delta(trial, stock, candidate_work, stock_work)})
    counters = {}
    for key in pairs[0]["delta"]:
        differences = [item["delta"][key] for item in pairs
                       if item["both_quality_pass"] and item["delta"][key] is not None]
        counters[key] = {"comparable_runs": len(differences), "total": sum(differences),
                         "lower": sum(x < 0 for x in differences), "equal": sum(x == 0 for x in differences),
                         "higher": sum(x > 0 for x in differences)}
        if key in COUNTERS:
            # 两边使用完全相同的可比样本，全部 728 次运行仍按原质量与惩罚规则计分。
            matched = [item for item in pairs if item["both_quality_pass"] and item["delta"][key] is not None]
            for arm in ("stock", "candidate"):
                counters[key][arm + "_total"] = sum(item[arm + "_work"][key] for item in matched) if matched else None
            if matched:
                require(counters[key]["candidate_total"] - counters[key]["stock_total"] == counters[key]["total"],
                        "配对计数与逐项差值不一致")
            else:
                counters[key]["total"] = None
    wall = comparisons["candidate/stock"]["wall"]
    exact = len(indices) == 182 and not stock_official_differences and not prior_differences
    all_quality = all(a["quality"] == a["valid"] == a["runs"] for a in arms.values())
    speed = wall["percent_change"] < 0 and wall["ratio_ci95"][-1] <= 1
    official_speed = comparisons["candidate/baseline"]["wall"]["ratio_ci95"][-1] <= 1
    return {
        "round": 278, "stage": STAGE, "role": plan["role"], "compiler_profile_mode": plan["compiler_profile_mode"],
        "processes": len(rows), "arms": arms, "model_count": plan["model_count"], "repeats": plan["repeats"],
        "threads": plan["threads"], "sgm_shift_seconds": plan["sgm_shift"], "comparisons": comparisons,
        "matched_candidate_minus_stock": counters, "matched_pairs": pairs,
        "candidate_stock_exact_pairs": len(indices) - len(candidate_stock_differences),
        "candidate_stock_trace_differences": candidate_stock_differences,
        "candidate_r276_exact_pairs": len(indices) - len(prior_differences),
        "candidate_r276_trace_differences": prior_differences,
        "trace_reference_raw_sha256": REFERENCE_RAW_SHA,
        "trace_reference_candidate_sha256": REFERENCE_CANDIDATE_SHA,
        "non_time_gate_pass": exact,
        "stock_official_exact_pairs": len(indices) - len(stock_official_differences),
        "stock_official_trace_differences": stock_official_differences,
        "all_quality_pass": all_quality, "matched_speed_supported": speed,
        "official_speed_supported": official_speed,
        "eligible_for_confirmation": bool(all_quality and exact and speed and official_speed
                                          and plan["compiler_profile_mode"] == "fresh-use"),
        "default_adopted": False, "final_stage_parity": False,
    }


def report_text(value):
    batch = "反序复验" if value["stage"] == "full_lp_confirmation" else "首批"
    lines = [f"# 第 278 轮固定单线程公开 LP 对照（{batch}）", "",
             f"构建模式为 {value['compiler_profile_mode']}。91 个公开 LP 各重复两次。"
             "四组均使用 1 线程、5 秒数值预算、35 秒墙钟时限和相同的原模型质量验收。"
             "SGM10 的平移量为 10 秒，表格显示单位为毫秒。", "",
             "沿用正式剖面的严格原版能复现正式规范化程序映像。匹配重训原版的回代计数有三对波动，"
             "规范化映像也有不同。候选对重训原版须更快，且对重训原版及正式版的端到端比值 95% 区间上限均须不超过 1。", "",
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
    lines += ["", f"候选与匹配重训原版有 {value['candidate_stock_exact_pairs']}/182 对非计时结果一致，"
              f"匹配重训原版与正式版有 {value['stock_official_exact_pairs']}/182 对一致。"
              f"组合候选与第 276 轮计分候选有 {value['candidate_r276_exact_pairs']}/182 对非计时一致。"
              "仅后两项须全部一致，跨轮计时不参与本批比较。"
              f"本批{gate}预先登记的构建、质量、非计时一致性及速度联合要求。"]
    if not value["non_time_gate_pass"]:
        lines += ["", "逐对非计时差异见 summary.json。"]
    lines += ["", "工作量取两臂均达标且双方均有该项记录的配对。联立 Newton 计数来自原生 V100_COUPLED 账本。"
              "真实检查包含各方向首验和后续候选检查，受控验收只记录严格验收未通过后实际执行的判断。"
              "本表包含第 276 轮 IPM 变化，窄化复用的单独影响另见增量对照。缺失计数以空缺符号表示。", "",
              "| 计数 | 配对数 | 匹配原版 | 候选 | 候选减原版 | 减少 / 相同 / 增加 |",
              "| --- | ---: | ---: | ---: | ---: | ---: |"]
    for key in COUNTERS:
        item = value["matched_candidate_minus_stock"][key]
        cells = " | ".join(str(item[name]) if item[name] is not None else "—"
                           for name in ("stock_total", "candidate_total", "total"))
        lines.append(f"| {key} | {item['comparable_runs']} | {cells} | "
                     f"{item['lower']} / {item['equal']} / {item['higher']} |")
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
        require(first["round"] == 278 and first["stage"] == STAGE and first["process_token"] != TOKEN
                and first["plan_sha256"] == plan_hash and first["raw_sha256"] == raw_hash
                and first["raw_path"] == str(raw) and first["processes"] == len(plan["jobs"])
                and first["compiler_profile_mode"] == plan["compiler_profile_mode"]
                and first["image_sha256"] == {arm: plan[f"{arm}_sha256"] for arm in ARMS}, "计时捕获凭据不同")
        with raw.open(encoding="utf-8") as stream:
            rows = [engine.p.benchmark.strict_json(line) for line in stream]
        value = summarize(rows, plan, engine, comparator)
        value.update(plan_sha256=plan_hash, raw_sha256=raw_hash)
        proof = {"round": 278, "process_token": TOKEN, "run_token": first["process_token"],
                 "plan_sha256": plan_hash, "raw_sha256": raw_hash, "run_proof_sha256": sha(captured),
                 "trace_reference_raw_sha256": REFERENCE_RAW_SHA, "trace_reference_replay_sha256": REFERENCE_REPLAY_SHA}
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
    parser.add_argument("--mode", choices=("fresh-use",), default="fresh-use")
    parser.add_argument("--sha")
    parser.add_argument("--build-sha", help="刷新模式在冻结时指定 matched-build-proof.json 的 SHA256")
    args = parser.parse_args()
    path, output = HERE / f"{args.mode}.json", HERE / f"{args.mode}-run"
    digest = args.build_sha.lower() if args.build_sha else None
    if args.action != "freeze":
        require(args.sha and sha(path) == args.sha, "冻结计划身份不同")
        saved = read(path)["matched_build_sha256"]
        require(digest is None or digest == saved, "构建摘要与冻结计划不同")
        digest = saved
    require(bool(digest), "计分只能使用匹配重训构建，冻结时提供 --build-sha")
    plan, engine, comparator = make_plan(args.mode, digest)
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
