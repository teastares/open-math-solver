"""用第 278 轮实测组合程序执行原定六阶段资格，沿用第 162 轮模板和第 214 轮兼容处理。"""
import argparse
from copy import deepcopy
from hashlib import file_digest
from importlib.util import module_from_spec, spec_from_file_location
import os
from pathlib import Path
import re
import sys

sys.dont_write_bytecode = True
SCRIPT = Path(__file__).resolve()
SCRATCH = SCRIPT.parent
ROOT = SCRATCH.parents[1]
RUNNER = SCRATCH / "run-official.ps1"
CANDIDATE_ROOT = ROOT / ".tools/solver-r278-20261213"
BATCH = CANDIDATE_ROOT / "public"
PRIOR = ROOT / ".tools/solver-r276-20261213"
LEGACY_PATH = ROOT / ".tools/solver-r214-protocol-20261204/official.py"
SHARING = LEGACY_PATH.with_name("windows_sharing.py")
V66 = ROOT / ".tools/solver-ipm-v66.exe"
VALIDATOR = ROOT / "knowledge/experiments/data/2026-11-20-normal-entry32/evidence/validation.py"
MANIFEST = ROOT / "knowledge/experiments/data/2026-12-04-bounded-lp-verification/evidence/production-adoption/manifest.json"
BUILD_RECEIPT = CANDIDATE_ROOT / "matched-build-proof.json"
CANDIDATE = CANDIDATE_ROOT / "fresh-candidate/solver-r278.exe"
STANDARD = ROOT / "build/release/solver.exe"
PUBLIC_HIGH = ROOT / "build/release/solver-r167.exe"
CANDIDATE_SHA = "87541c1658d2d302a7bf8e0253605119eb76630acd1a96e2a16b37569de10d9f"
STANDARD_SHA = "0f855fea5515161f119d48dcbfbe32cb656a20b5548a2f6ecfac33643a51de06"
HIGH_SHA = "76ea3fc02f9d6f4e5c17d3e5c625594553eea42b7d585eefae091723e067126c"
PAIR_PROOF = BATCH / "paired-confirmation-proof.json"
PAIRED = BATCH / "paired-confirmation.json"
PINS = {
    LEGACY_PATH: "d7e97b5808b532b10956235bdb10ed1ac63a0d2f0274e2e7cdb62b71615e6af8",
    SHARING: "15e551c23df8294d10b3328675b64dc101173fb6586c75c3b7dfc484a4542757",
    VALIDATOR: "1901c40affdc9ab1241626e6813703b69b259b1a221f6153dbb45193e264ec51",
    MANIFEST: "2ef9065d68ef775b2b2e4fca192439302fa80d8ef9b2b6fe3b961e1c9d4f896c",
    ROOT / 'scripts/replay_lp_protocol.py': "6ff0b23b4e6ee1e4c6ab5fce5f9505a9bcd66874320701b42f937315726375a9",
    ROOT / 'scripts/benchmark.py': "cab6f28ac8cf38fea5724d29eca987f1242b91ea56db5a8a4015ebeccc931893",
    ROOT / 'scripts/compare_lp.py': "bb16318842d144b3de764af3a4b12941595b1bb391198348e928aaad0be66e44",
    PRIOR / 'matched-build-proof.json': "a7307e38d30e551fb78c64e59933ab5940528630b769c3f30b42596f2b1fd86a",
    PRIOR / 'source/ipm_coupled.hpp': "6a5ad721020743493471ee86e911e1bf3edcccc9e78278bc7fc72ba2d3ce8fac",
    PRIOR / 'source/overlay.json': "5112604732d6eb359dd8ba7fe67007d6a23addab26f13d752cd8acc95e4d0fca",
    PRIOR / 'fresh-candidate/proof.json': "e2cd5d5ef6dad7d843a9249361dbc802adf585fd0aae0d6f0211e3d251521c51",
    PRIOR / 'training-candidate/solver.profdata': "dacdda789cdae55b1520679c80897d161d28738472d3b4e3c049146f8b2b337c",
    PRIOR / 'training-candidate/proof.json': "eed34689e0316c6de35155ede392b9cea8c032a0f02075ed568dc17b925221a2",
    BUILD_RECEIPT: "744633d9f3752fc49c0642bdb415a702b057395869eb6558af52f15297ab6326",
    BATCH / 'performance.py': "e9ce3ece8b961faedecc38d58efe9f89b42bf03713e1e8f4ae979d49f8da0be6",
    BATCH / 'confirmation.py': "16a1d751b6fe7d416c6bdc4fdb53587abb28db8f0ce0e002a0af44b28752ec6d",
    BATCH / 'fresh-use.json': "a0ebcfed7f0e6817cea6c1b07276e2738bd5b686a5ecdb754b9ecf427b73a831",
    BATCH / 'fresh-use-run/replay-proof.json': "1d07959aa3e62bd85a6eb24562197b49ceb3e9df8af1a3cdc0f6084da5ec6a5e",
    CANDIDATE_ROOT / 'stock-training-delta.json': "2d41df4e28a700034927d4d71306c43ac0ddbe8439b57b0ac03da6c20d39d644",
    CANDIDATE_ROOT / 'ir-audit/summary.json': "79d77ab108119f68c2121519b68d966e0381ff4f7167ce072ccce4b4cfbfda69",
    CANDIDATE_ROOT / 'ir-audit/overlap-excerpt.ll': "94e55905228648968199703a5d0c97c6da7b5d6db5094a07d0cd9b175e60b724",
    CANDIDATE_ROOT / 'training-candidate/solver.profdata': "4039b9e7916abc319ebedf64c406e390fe4cfd565fd50516712523b925cd17fb",
    CANDIDATE_ROOT / 'source/normal_cholesky.cpp': "f1b3b09a3146e52724b4f6500b260b857e7c3d7aba3ca9686de243139859b4bb",
    V66: "e8ae61ff3572b3603bf11509d58363d97d6886d373239994ff4235fa39a06787",
    BATCH / "confirmation.json": "2aaadb98dd9d02b57875ff697306a3cf58eb40b19a1eba47044fb69b253644d1",
    BATCH / 'compare_batches.py': "d6d6c1d73d457720c00074a3594cd469e16f91835fcebbbbd50360c7537aa4f0",
    BATCH / 'confirmation-run/replay-proof.json': "82f970f6a59440030a420f692b9e2e79b4a3d54700c1b2e37fdcd11731befecc",
    CANDIDATE: CANDIDATE_SHA, STANDARD: STANDARD_SHA, PUBLIC_HIGH: HIGH_SHA,
}


def pinned_module(path, name):
    with path.open("rb") as stream:
        if file_digest(stream, "sha256").hexdigest() != PINS[path]:
            raise RuntimeError(f"驱动脚本变化 {path}")
    spec = spec_from_file_location(name, path)
    module = module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


legacy = pinned_module(LEGACY_PATH, "r278_release_legacy")
sharing = pinned_module(SHARING, "r278_release_sharing")
confirmation = pinned_module(BATCH / "confirmation.py", "r278_release_batches")
protocol = legacy.protocol
require, sha, protect, read = legacy.require, legacy.sha, legacy.protect, protocol.read
STAGES = legacy.STAGES
COMPATIBILITY = "original_runtime_algorithm_options_off; scoped_PGO_USE_retained"


def path_under_scratch(path):
    path = path.resolve()
    require(path != SCRATCH and path.is_relative_to(SCRATCH),
            "正式验证计划和结果须落在本轮独立目录")
    return path


def stage_groups():
    original = legacy.template()
    groups = legacy.make_groups(original, CANDIDATE)
    require(tuple(groups) == tuple(STAGES) and sum(STAGES.values()) == 500,
            "原六阶段顺序或 500 次额度不符")
    for stage, count in STAGES.items():
        runs = groups[stage]["runs"]
        require(len(runs) == count and
                {Path(job["command"][0]) for job in runs} == {CANDIDATE, legacy.V66},
                f"冻结真实程序角色不符 {stage}")
        if stage == "highs":
            require(all(job["variant"] != "highs" or
                        job["command"][0] == str(legacy.V66) and
                        dict(zip(job["command"][3::2], job["command"][4::2]))["--backend"] == "highs"
                        for job in runs), "原最终 HiGHS 未由实际 v66 HiGHS 后端绑定")
    return original, groups


def fixed_assets():
    locked = {str(path): digest for path, digest in PINS.items()}
    require(legacy.SHARED == VALIDATOR and legacy.SHARED_SHA == PINS[VALIDATOR]
            and legacy.V66 == V66 and legacy.V66_SHA == PINS[V66]
            and tuple(STAGES.values()) == (22, 12, 66, 36, 182, 182),
            "原验证器、参考程序或阶段规模变化")
    protect(locked, legacy.TEMPLATE, legacy.TEMPLATE_SHA)
    for script in (SCRIPT, RUNNER):
        protect(locked, script, sha(script))
    for module in (protocol, protocol.benchmark, protocol.compare_lp):
        require(Path(module.__file__).resolve() in PINS, "实际使用的协议模块不在冻结范围")
    parent = read(MANIFEST)
    require(parent["round"] == 230 and parent["production_adoption"] and
            parent["official_solver_sha256"] == STANDARD_SHA and
            len(parent["active_sources"]) == 159 and len(parent["release_files"]) == 5,
            "本轮正式父版不是第 230 轮")
    for root, records in ((ROOT, parent["active_sources"]), (STANDARD.parent, parent["release_files"])):
        for path, expected in records.items():
            protect(locked, root / path, expected)
    for key in ("profile", "scoped_profile", "scoped_hook"):
        protect(locked, ROOT / parent[key], parent[key + "_sha256"])
    return locked


def check_builds(plan, locked):
    require(plan["matched_build_sha256"] == PINS[BUILD_RECEIPT] and
            plan["validation_protocol"] == str(VALIDATOR) and
            plan["strict_stock_pe_match"] is True and plan["refreshed_stock_pe_match"] is False
            and plan["stock_profile_byte_identical"] is False,
            "原计数重编、匹配重训或组合构建身份不符")
    for arm, path in (("candidate", CANDIDATE), ("baseline", STANDARD), ("highs", PUBLIC_HIGH)):
        require(plan[arm] == str(path) and plan[arm + "_sha256"] == PINS[path], "参测角色不符 " + arm)
    pair = read(BUILD_RECEIPT)
    require(pair["passed"] is True and pair["official_sha256"] == STANDARD_SHA
            and pair["stock_profile_byte_identical"] is pair["refreshed_stock_matches_formal_pe_normalized"] is False,
            "匹配训练的原版差异披露变化")
    # 两份计数分别属于两个编译单元。末次链接复用第 276 轮直接对象及静态库。
    edges = {}
    for idx, folder, source in ((276, PRIOR, "ipm_coupled.hpp"), (278, CANDIDATE_ROOT, "normal_cholesky.cpp")):
        matched = read(folder / "matched-build-proof.json")
        build = matched["builds"]["candidate"]
        train = matched["training_proofs"]["candidate"]
        proof_path = folder / "fresh-candidate/proof.json"
        train_path = folder / ("paired-training-candidate/proof.json" if idx == 278 else "training-candidate/proof.json")
        require(matched["round"] == idx and matched["passed"] and build["path"] == str(proof_path)
                and train["path"] == str(train_path) and matched["official_sha256"] == STANDARD_SHA,
                f"计数或组合候选构建回执不符 {idx}")
        protect(locked, proof_path, build["sha256"])
        protect(locked, train_path, train["sha256"])
        receipt, training = read(proof_path), read(train_path)
        profile = folder / "training-candidate/solver.profdata"
        name = folder / "source" / source
        require(training["passed"] and training["synthetic_only"] and training["models"] == 20
                and training["training_plan_sha256"] == pair["training_plan_sha256"]
                and training["other_records_bit_identical"] and receipt["passed"]
                and receipt["arm"] == training["arm"] == "candidate" and receipt["mode"] == "fresh-use"
                and receipt["profile_path"] == training["profile"] == str(profile)
                and receipt["profile_sha256"] == training["profile_sha256"] == PINS[profile]
                and receipt["candidate_source_sha256"] == PINS[name]
                and receipt["exe_sha256"] == build["exe_sha256"] and receipt["exe"] == build["exe"]
                and "-no-pgo-warn-mismatch-comdat-weak=false" in receipt["compile_argv"],
                f"编译边、弱链接诊断或训练记录不符 {idx}")
        for file, digest in ((receipt["object"], receipt["object_sha256"]),
                             (receipt["archive"]["path"], receipt["archive"]["sha256"]),
                             (receipt["exe"], receipt["exe_sha256"]),
                             (training["training_plan"], training["training_plan_sha256"])):
            protect(locked, file, digest)
        edges[idx] = receipt
    ipm, normal = edges[276], edges[278]
    require(normal["exe"] == str(CANDIDATE) and normal["exe_sha256"] == CANDIDATE_SHA
            and normal["link_argv"].count(ipm["object"]) == 1
            and all(edge["archive"]["path"] in normal["link_argv"] for edge in (normal, ipm))
            and ipm["exe_sha256"] == plan["trace_reference_candidate_sha256"],
            "组合程序未绑定实际计分的第 276 轮对象和本轮 Normal 归档")
    return {str(i): {"profile": p["profile_path"], "profile_sha256": p["profile_sha256"],
                     "source_sha256": p["candidate_source_sha256"], "object_sha256": p["object_sha256"]}
            for i, p in edges.items()}


def check_batch(label, replay_sha, locked):
    path = BATCH / (label + ".json")
    replay = BATCH / (label + "-run/replay-proof.json")
    plan = read(path)
    summary, tokens = confirmation.verified_batch(plan, path, PINS[path], replay, replay_sha, locked)
    require(confirmation.gates(summary) and plan["compiler_profile_mode"] == "fresh-use"
            and summary["eligible_for_confirmation"] is True,
            "质量、两项非计时结果或速度条件未达标 " + label)
    for name, digest in plan["protected"].items():
        protect(locked, name, digest)
    folder = replay.parent
    files = dict(plan=path, raw=folder / "runs.jsonl", capture=folder / "run-proof.json",
                 analysis=folder / "analysis-proof.json", replay=replay, report=folder / "report.md",
                 summary=folder / "summary.json")
    evidence = {k: [str(p), locked[str(p)]] for k, p in files.items()}
    return plan, tokens, evidence


def check_reverse(primary):
    reverse_path = BATCH / "confirmation.json"
    require(sha(reverse_path) == PINS[reverse_path], "反序调度变化")
    reverse = read(reverse_path)
    require(reverse["reverse_confirmation"] and reverse["stage"] == "full_lp_confirmation"
            and reverse["primary_plan_sha256"] == PINS[BATCH / "fresh-use.json"]
            and reverse["primary_replay_sha256"] == PINS[BATCH / "fresh-use-run/replay-proof.json"]
            and reverse["primary_raw_sha256"] == read(BATCH / "fresh-use-run/replay-proof.json")["raw_sha256"]
            and len(primary["jobs"]) == len(reverse["jobs"]) == 728,
            "反序的首批来源、调度或规模变化")
    for index, job in enumerate(reverse["jobs"]):
        expected = deepcopy(primary["jobs"][index // 4 * 4 + 3 - index % 4])
        expected["entry"]["position_in_pair"] = index % 4
        require(protocol.typed_equal(job, expected), f"组内反序发生额外变化 {index}")
    return reverse


def inputs():
    original, groups = stage_groups()
    locked = fixed_assets()
    first, tokens, evidence = check_batch("fresh-use", PINS[BATCH / "fresh-use-run/replay-proof.json"], locked)
    edges = check_builds(first, locked)
    reverse = check_reverse(first)
    require(check_builds(reverse, locked) == edges, "反序构建身份与首批不符")
    for group in groups.values():
        for job in group["runs"]:
            protect(locked, job["input"], job["sha256"])
    for item, digest in PINS.items():
        require(sha(item) == digest, f"本轮固定输入变化 {item}")
    return original, groups, locked, tokens, evidence, edges


def make_plan(paired_sha):
    require(isinstance(paired_sha, str) and re.fullmatch("[0-9a-f]{64}", paired_sha)
            and sha(PAIR_PROOF) == paired_sha, "需要真实双批复算证明和对应 SHA256")
    original, groups, locked, first_tokens, first, edges = inputs()
    pair = read(PAIR_PROOF)
    require(pair["round"] == 278 and pair["fully_identical"] is True
            and pair["both_batches_passed"] is pair["primary_passed"] is pair["confirmation_passed"] is True
            and pair["primary_replay_sha256"] == first["replay"][1]
            and pair["confirmation_script_sha256"] == PINS[BATCH / "confirmation.py"]
            and pair["confirmation_replay_sha256"] == PINS[BATCH / "confirmation-run/replay-proof.json"]
            and pair["paired_confirmation_sha256"] == sha(PAIRED),
            "双批结果或反序复算未通过，禁止发布验证")
    protect(locked, PAIR_PROOF, paired_sha)
    protect(locked, PAIRED, pair["paired_confirmation_sha256"])
    protect(locked, BATCH / "compare_batches.py", pair["comparison_script_sha256"])
    _, reverse_tokens, reverse = check_batch("confirmation", pair["confirmation_replay_sha256"], locked)
    require(len(set((*first_tokens, *reverse_tokens, pair["process_token"], pair["analysis_token"]))) == 8,
            "两次独立采集、分析、复核及跨批复核没有使用独立进程")
    for prefix, evidence in (("primary", first), ("confirmation", reverse)):
        for name in ("plan", "raw", "replay"):
            require(pair[prefix + "_" + name + "_sha256"] == evidence[name][1],
                    f"双批复算凭据的来源变化 {prefix} {name}")
    # 正式发布资格与四臂判定分开，独立的增量诊断不改变进阶资格。
    plan = {key: original[key] for key in legacy.RESOURCE_KEYS}
    plan.update(round=278, candidate=str(CANDIDATE), candidate_sha256=CANDIDATE_SHA,
                compatibility_binary=str(CANDIDATE), compatibility_sha256=CANDIDATE_SHA,
                public_baseline=str(STANDARD), public_baseline_sha256=STANDARD_SHA,
                public_highs=str(PUBLIC_HIGH), public_highs_sha256=HIGH_SHA,
                reference=str(V66), reference_sha256=PINS[V66], validation_protocol=str(VALIDATOR),
                original_template_sha256=legacy.TEMPLATE_SHA, production_manifest_sha256=PINS[MANIFEST],
                build_proof=str(BUILD_RECEIPT), build_proof_sha256=PINS[BUILD_RECEIPT],
                changed_sources=["include/solver/detail/ipm_coupled.hpp", "src/normal_cholesky.cpp"],
                profile_edges=edges, stock_profile_byte_identical=False, refreshed_stock_pe_match=False,
                paired_proof=str(PAIR_PROOF), paired_proof_sha256=paired_sha,
                paired_evidence={"first": first, "reverse": reverse}, stages=groups,
                protected=locked, compatibility_policy=COMPATIBILITY)
    protocol.check_protected(plan)
    return plan


def freeze(output, paired_sha):
    require(not output.exists(), "禁止覆盖已冻结的发布计划")
    plan = make_plan(paired_sha)
    protocol.save(output, plan)
    print(f"原六阶段 500 条与同一参测程序已冻结，SHA {sha(output)}。", flush=True)


def checked_plan(path, expected):
    require(sha(path) == expected, "发布计划 SHA 不符")
    plan = read(path)
    rebuilt = make_plan(plan["paired_proof_sha256"])
    require(protocol.typed_equal(plan, rebuilt) and sha(path) == expected,
            "冻结的发布计划无法原样重建")
    return plan


def run(path, expected, output, stage):
    require(not any(key.upper().startswith(("SOLVER_NORMAL_", "SOLVER_AAT_UPDATE_OBSERVATION_",
                "SOLVER_R209_", "SOLVER_R211_", "SOLVER_R212_", "LLVM_PROFILE_"))
                for key in os.environ), "环境包含额外观察或 LLVM 采样选项")
    plan = checked_plan(path, expected)
    for required in list(STAGES)[:list(STAGES).index(stage)]:
        summary = protocol.read(output / required / "summary.json")
        require(summary["plan_sha256"] == expected and summary["valid_processes"] is True
                and summary["raw_sha256"] == sha(output / required / "runs.jsonl"),
                f"前序阶段未通过实际进程和原件核验 {required}")
    with sharing.hold_readonly((CANDIDATE, legacy.V66, path)):
        require(sha(path) == expected, "取得只读共享句柄后计划散列不符")
        if stage.startswith("compatibility-"):
            protocol.stripped = legacy.normalized_off
        try:
            protocol.run(path, output, stage)
        finally:
            protocol.stripped = legacy.LEGACY_STRIPPED


def audit(path, expected, output):
    plan = checked_plan(path, expected)
    results = {}
    for stage, count in STAGES.items():
        folder = output / stage
        raw = folder / "runs.jsonl"
        result = protocol.read(folder / "summary.json")
        settings = plan["stages"][stage]
        require(protocol.typed_equal(protocol.read(folder / "manifest.json"),
                    {"plan_sha256": expected, "stage": stage, **settings}),
                f"阶段现场清单不符 {stage}")
        with raw.open(encoding="utf-8") as handle:
            rows = [protocol.benchmark.strict_json(line) for line in handle]
        require(len(rows) == count and all(
            row["run_index"] == index and row["requested_variant"] == job["variant"]
            and row["command"] == job["command"] and row["input"] == job["input"]
            for index, (row, job) in enumerate(zip(rows, settings["runs"], strict=True))),
            f"阶段原件缺失或调度不同 {stage}")
        rebuilt = protocol.compare_lp.summarize(rows, settings["models"], settings["repeats"],
                    plan["wall_timeout"], plan["time_limit"], tuple(settings["variants"]))
        rebuilt.update(valid_processes=all(row["valid_process"] for row in rows),
                       plan_sha256=expected, raw_sha256=sha(raw))
        if stage.startswith("compatibility-"):
            rebuilt["compatibility_pairs"] = [
                dict(input=a["input"], passed=a["returncode"] == b["returncode"]
                     and protocol.typed_equal(legacy.normalized_off(a["report"]),
                                              legacy.normalized_off(b["report"])))
                for a, b in zip(rows[::2], rows[1::2], strict=True)]
            rebuilt["compatibility_passed"] = all(pair["passed"] for pair in rebuilt["compatibility_pairs"])
            require(rebuilt["compatibility_passed"] is True, f"关闭兼容未通过 {stage}")
        require(rebuilt["valid_processes"] is True and protocol.typed_equal(rebuilt, result),
                f"阶段原件无法完全复算或实际进程无效 {stage}")
        results[stage] = result
    gate = protocol.gate(results["development"], results["probe"])
    require(gate["eligible_for_netlib"], "原扩集门未通过")
    final_summary = results["highs"]
    final = final_summary["variants"]
    quality = {name: stats["all_repeats_quality_pass_model_count"] for name, stats in final.items()}
    wall = {name: stats["penalized_wall_sgm10_seconds"] for name, stats in final.items()}
    no_loss = all(model["quality_pass_counts"]["diagnostic_on"] >= model["quality_pass_counts"]["highs"]
                  for model in final_summary["models"])
    release_gate = no_loss and quality == {"diagnostic_on": 91, "highs": 91}
    parity = no_loss and quality["diagnostic_on"] >= quality["highs"] and wall["diagnostic_on"] <= wall["highs"]
    report = dict(round=278, runs=500, plan_sha256=expected, stage_counts=STAGES,
                  candidate_sha256=CANDIDATE_SHA, valid_processes=True, official_protocol_passed=True,
                  release_gate_pass=release_gate, no_per_model_quality_loss=no_loss,
                  quality=quality, wall=wall, relative_slower_pct=100 * (wall["diagnostic_on"] / wall["highs"] - 1),
                  goal_achieved=parity, development_probe_gate=gate,
                  raw_sha256={stage: result["raw_sha256"] for stage, result in results.items()})
    path_out = output / "closeout.json"
    require(not path_out.exists(), "拒绝覆盖独立发布验收报告")
    protocol.save(path_out, report)
    print(report, flush=True)
    require(release_gate, "末组双方未全部达到 91/91 或逐题质量有损失，禁止发布")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    sub = parser.add_subparsers(dest="action", required=True)
    sub.add_parser("check-template")
    inspect_args = sub.add_parser("check-batches")
    inspect_args.add_argument("--paired-proof-sha256", required=True)
    freeze_args = sub.add_parser("freeze")
    freeze_args.add_argument("--paired-proof-sha256", required=True)
    freeze_args.add_argument("--authorized", action="store_true")
    freeze_args.add_argument("--output", type=Path, required=True)
    for action in ("run", "audit"):
        stage_args = sub.add_parser(action)
        stage_args.add_argument("--authorized", action="store_true")
        stage_args.add_argument("--plan", type=Path, required=True)
        stage_args.add_argument("--plan-sha256", required=True)
        stage_args.add_argument("--output", type=Path, required=True)
        if action == "run":
            stage_args.add_argument("--stage", choices=tuple(STAGES), required=True)
    args = parser.parse_args()
    if args.action not in ("check-template", "check-batches"):
        require(args.authorized, "运行时需要显式指定已授权的正式六阶段执行")
    if args.action == "check-template":
        _, groups, locked, _, _, _ = inputs()
        protocol.check_protected({"protected": locked})
        print(f"模板 {sum(len(group['runs']) for group in groups.values())} 项、首批、反序调度与双源构建核对通过。"
              "未核对反序计分结论，未冻结或启动求解。")
    elif args.action == "check-batches":
        make_plan(args.paired_proof_sha256.lower())
        print("两批均通过，500 项资格调度在内存中核对通过。未冻结或启动求解。")
    elif args.action == "freeze":
        freeze(path_under_scratch(args.output), args.paired_proof_sha256.lower())
    elif args.action == "run":
        run(path_under_scratch(args.plan), args.plan_sha256.lower(), path_under_scratch(args.output), args.stage)
    else:
        audit(path_under_scratch(args.plan), args.plan_sha256.lower(), path_under_scratch(args.output))


if __name__ == "__main__":
    main()
