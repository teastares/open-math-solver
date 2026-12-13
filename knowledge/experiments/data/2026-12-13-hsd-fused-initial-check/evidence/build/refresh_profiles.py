"""以相同且独立的 20 个合成 LP 刷新两臂齐次首验与联立搜索的 控制流记录。"""
from collections import Counter
from concurrent.futures import ThreadPoolExecutor
from hashlib import sha256
import json
import os
from pathlib import Path
import re
import subprocess

from build_isolated import (HERE, ROOT, SOURCE, HEADER, CANDIDATE, OVERLAY, IMAGE_REVIEW,
                            candidate_files, import_path, read, require, save, sha)
pe = import_path(IMAGE_REVIEW, "r276_machine_image")

TRAIN = ROOT / "knowledge/experiments/data/2026-12-04-solver-ir-pgo/evidence/training/training-plan.json"
TRAIN_SHA = "bfadc4c9d3cf476cfdb7bc9cd33d60f7a822055b7de2529a27088d96448dcb21"
PUBLIC = ROOT / "knowledge/experiments/data/2026-12-05-dsyrk-beta-zero/evidence/public/plan.json"
PUBLIC_SHA = "3b9a912af671df7ba4e304b5c5ebe845463b0833dc3f19f02489af1a5fa7aa1c"
TOOLS = ROOT / ".tools/python-3.14.8/python.exe"
BUILDER = HERE / "build_isolated.py"
ARMS = ("stock", "candidate")
SOURCE_PINS = ("candidate_source_sha256", "overlay_sha256")

# 绑定本次两臂的严格编译、插桩构建、正式定义和未改名的模板实例。
FIXED = {
    SOURCE: "ae6c0528b67aaa349387fa1ff2120d592fb724a2b6f6bf18fe6323bc25102aea",
    HEADER: "a68157e158469293a80a8e49864af625cebb00be7bf886efa8ad6bed6c2c7940",
    CANDIDATE: "6a5ad721020743493471ee86e911e1bf3edcccc9e78278bc7fc72ba2d3ce8fac",
    OVERLAY: "5112604732d6eb359dd8ba7fe67007d6a23addab26f13d752cd8acc95e4d0fca",
    BUILDER: "b1a66f93a83921375b5d2ff7cf048ef560fe6bb9c0d382209793ccd119944228",
    HERE / "strict-stock/proof.json": "c82dc5ba753da599a5f3121354f2fe61cc263ebbb6258e9e7b8d96767057c847",
    HERE / "strict-candidate/proof.json": "2067f7d1ad2f909a2d6d9ebc9f4ea80e47d58fbf0e2520856eeae1471ec68537",
    HERE / "generate-stock/proof.json": "7cf836e71640f8a524f8b295cfb9c99a3aad6715be0beb988be60a1f9c6ebe98",
    HERE / "generate-candidate/proof.json": "29e464166a0933c36a336d44fe1f76eb59163d2e3d37cef3911f8898fa361de1",
}
PROFILE_SHA = "b4dcfc411f377c01b79bd34422c4a6d15321cc0de085f8f2d2da4b81c5487931"
SOLVE_NAME_SHA = "9eb7429cfce4919680318d71a8ae3897e3776b56cd8cc1ef5cd87f2500b05fba"
SOLVE_RECORD_SHA = "85036ad376c631a587574249938bda9b491b838641a5a985d9289d62c173e8a3"
SOLVE_PREFIX = "_ZN6solver6detail11ipm_coupled5solveILb1EEE"
HELPER_PREFIX = "_ZN6solver6detail11ipm_coupled14implementation16infinity_trigger"
WEAK_WARNING = "-no-pgo-warn-mismatch-comdat-weak=false"


def digest(value):
    return sha256(value.encode("utf-8")).hexdigest()


def verify_inputs():
    require(all(sha(path) == value for path, value in FIXED.items()) and
            candidate_files() == {key: FIXED[key] for key in (OVERLAY, CANDIDATE)},
            "冻结的严格编译、生成编译、头文件或覆盖路径变化")
    for arm in ARMS:
        for mode in ("strict", "generate"):
            folder = HERE / f"{mode}-{arm}"
            receipt = read(folder / "proof.json")
            expect = (FIXED[CANDIDATE], FIXED[OVERLAY]) if arm == "candidate" else (None, None)
            require(receipt["original_ipm_sha256"] == FIXED[SOURCE] and
                    receipt["original_header_sha256"] == FIXED[HEADER] and
                    tuple(receipt[k] for k in SOURCE_PINS) == expect and
                    receipt["compile_log_sha256"] == sha(folder / "compile.log") and
                    receipt["compile_argv"] == read(folder / "compile-command.json") and
                    receipt["compile_returncode"] == 0 and receipt["passed"] and
                    receipt["object_sha256"] == sha(receipt["object"]) and
                    receipt["exe_sha256"] == sha(receipt["exe"]),
                    f"隔离编译输入与实物不符 {mode} {arm}")


def profile_blocks(tool, path):
    process = subprocess.run([tool, "show", "--all-functions", "--text", path], capture_output=True,
                             timeout=90, check=True)
    text = process.stdout.decode("utf-8").replace("\r\n", "\n")
    require(not process.stderr and text.startswith(":ir\n"), "没有读到 LLVM IR 剖面")
    return [block.strip() for block in text.removeprefix(":ir\n").split("\n\n") if block.strip()]


def identity(block):
    lines = block.splitlines()
    require(len(lines) > 6 and lines[1] == "# Func Hash:" and lines[3] == "# Num Counters:" and
            lines[5] == "# Counter Values:" and 0 < int(lines[4]) <= len(lines) - 6,
            "无法读取 LLVM 记录键及计数向量")
    return lines[0], int(lines[2])


def llvm(tool, args, log):
    process = subprocess.run([tool, *args], capture_output=True, timeout=90)
    log.write_bytes(process.stdout + process.stderr)
    require(process.returncode == 0 and not process.stderr, f"LLVM 计数处理失败 {log}")


def capture(arm, train, tool, expected_source, prior):
    generation = HERE / f"generate-{arm}/proof.json"
    receipt = read(generation)
    exe = Path(receipt["exe"])
    expected = receipt["exe_sha256"]
    require(receipt["round"] == 276 and receipt["role"] == "isolated_ipm_relink" and
            receipt["formal_compile_argv"] == prior["formal_compile_argv"] and
            receipt["formal_sha256"] == prior["formal_sha256"] and
            receipt["locked_inputs"][str(BUILDER)] == sha(BUILDER) and
            Path(receipt["exe"]) == generation.parent / "solver-r276.exe" and
            receipt["passed"] and receipt["arm"] == arm and receipt["mode"] == "generate" and sha(exe) == expected and
            all(receipt[key] == digest for key, digest in expected_source.items()),
            f"隔离训练程序身份变化 {arm}")
    plus = HERE / f"training-{arm}"
    plus.mkdir(exist_ok=False)
    logs = plus / "runs.jsonl"
    environment = {key: value for key, value in os.environ.items()
                   if not key.upper().startswith(("OPENBLAS_", "SOLVER_R", "SOLVER_V", "SOLVER_OPENBLAS_",
                                                  "SOLVER_NORMAL_", "GOTO_NUM_THREADS", "LLVM_PROFILE_FILE"))}
    environment.update(dict.fromkeys(("OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS", "MKL_NUM_THREADS"), "1"))
    raw_profiles = {}
    with logs.open("x", encoding="utf-8", newline="\n") as stream:
        for index, job in enumerate(train["jobs"]):
            model = Path(job["path"])
            argv = [str(exe), *job["command"][1:]]
            require(argv[1:3] == ["solve", str(model)] and sha(model) == job["sha256"] and sha(exe) == expected,
                    f"训练输入或命令与原冻结不同 {arm} {index}")
            trace = plus / f"{index:02d}.profraw"
            process = subprocess.run(argv, cwd=ROOT, env={**environment, "LLVM_PROFILE_FILE": str(trace)},
                                     capture_output=True, timeout=train["timeout"])
            output, error = (data.decode("utf-8") for data in (process.stdout, process.stderr))
            status = json.loads(output).get("status") if output else None
            trace_sha = sha(trace) if trace.exists() else None
            stream.write(json.dumps({"index": index, "arm": arm, "argv": argv, "status": status,
                                     "model_sha256": job["sha256"], "returncode": process.returncode,
                                     "stdout": output, "stderr": error, "profile_sha256": trace_sha},
                                    ensure_ascii=False, allow_nan=False) + "\n")
            stream.flush()
            require(status == "optimal" and process.returncode == 0 and trace_sha and trace.stat().st_size > 0,
                    f"独立训练未产生最优报告和 IR 计数 {arm} {index}")
            raw_profiles[trace] = trace_sha
    merged = plus / "generated.profdata"
    llvm(tool, ["merge", "--failure-mode=any", "-o", merged, *raw_profiles], plus / "merge.log")
    raw_blocks = profile_blocks(tool, merged)
    generated = {identity(block): block for block in raw_blocks}
    require(len(generated) == len(raw_blocks), "独立训练的 LLVM 记录键不唯一")
    require(sha(exe) == expected and all(sha(p) == d for p, d in receipt["locked_inputs"].items()) and
            all(sha(job["path"]) == job["sha256"] for job in train["jobs"]),
            "收集合成训练计数期间输入变化")
    return generated, raw_profiles


def select(arm, collected, installed, changes, extra_names, tool):
    generation = HERE / f"generate-{arm}/proof.json"
    plus = HERE / f"training-{arm}"
    logs = plus / "runs.jsonl"
    generated, raw_profiles = collected
    targets = {}
    for old, new in changes.items():
        pair = new if arm == "candidate" else old
        require(pair in generated, f"未找到独立训练的控制流 {arm} {pair}")
        parts = generated[pair].splitlines()
        require(any(int(value) > 0 for value in parts[6:6 + int(parts[4])]),
                f"已存函数的独立训练计数为零 {arm} {pair}")
        require(arm != "stock" or generated[pair] in installed,
                f"新训原版的控制流计数或间接调用目标与原计数不符 {pair}")
        targets[old] = pair
    added = []
    for name in (extra_names if arm == "candidate" else ()):
        forms = [pair for pair in generated if pair[0] == name]
        require(len(forms) == 1 and all(identity(block)[0] != name for block in installed),
                f"缺失函数训练记录不唯一或已存在 {arm} {name}")
        added.append(forms[0])
    replaced = [generated[targets[identity(block)]] if identity(block) in targets else block
                for block in installed]
    replaced.extend(generated[pair] for pair in added)
    imported = plus / "selected-profile.txt"
    imported.write_text(":ir\n" + "\n\n".join(replaced) + "\n", encoding="utf-8", newline="\n")
    refreshed = plus / "solver.profdata"
    llvm(tool, ["merge", "--failure-mode=any", "-o", refreshed, imported], plus / "import.log")
    final = profile_blocks(tool, refreshed)
    changed_pairs = set(targets.values()) | set(added)
    before_other = Counter(block for block in installed if identity(block) not in changes)
    after_other = Counter(block for block in final if identity(block) not in changed_pairs)
    require(arm != "stock" or sha(refreshed) == PROFILE_SHA,
            "原版重训后剖面必须与生产剖面整文件逐字节一致")
    require(Counter(final) == Counter(replaced) and before_other == after_other and
            generated.keys() <= {identity(block) for block in final} and
            all(sha(file) == expected for file, expected in raw_profiles.items()),
            f"刷新剖面更改了所选函数以外的记录 {arm}")
    proof = plus / "proof.json"
    records = {identity(block): block for block in installed}
    details = [{"function": pair[0], "formal_hash": prior[1], "trained_hash": pair[1],
                "formal_record_sha256": digest(records[prior]), "trained_record_sha256": digest(generated[pair]),
                "formal_counters": int(records[prior].splitlines()[4]),
                "trained_counters": int(generated[pair].splitlines()[4]),
                "target_record_exact_original": generated[pair] in installed}
               for prior, pair in targets.items()]
    save(proof, {"round": 276, "role": "isolated_synthetic_profile_refresh", "passed": True,
                 "arm": arm, "synthetic_only": True, "models": len(raw_profiles), "training_plan": str(TRAIN),
                 "training_plan_sha256": TRAIN_SHA, "isolated_build_proof": str(generation),
                 "isolated_build_sha256": sha(generation), "training_raw_sha256": sha(logs),
                 "per_model_profile_sha256": {path.name: value for path, value in raw_profiles.items()},
                 "profile": str(refreshed), "profile_sha256": sha(refreshed), "functions": details,
                 "generated_profile_sha256": sha(plus / "generated.profdata"),
                 "selected_profile_sha256": sha(imported), "original_profile_sha256": PROFILE_SHA,
                 "added_functions": [{"function": pair[0], "trained_hash": pair[1],
                                      "trained_record_sha256": digest(generated[pair]),
                                      "trained_counters": int(generated[pair].splitlines()[4])} for pair in added],
                 **(details[0] if len(details) == 1 else {}), "records": len(final),
                 "unchanged_other_records": sum(before_other.values()), "other_records_bit_identical": True})
    print(f"训练 {arm} {len(raw_profiles)} 个合成 LP，{sum(before_other.values())} 条未选记录不变：{sha(proof)}",
          flush=True)
    return refreshed, proof


def relink(arm, profile, expected_source):
    label = f"fresh-{arm}"
    argv = [str(TOOLS), "-B", str(BUILDER), "--arm", arm, "--mode", "fresh-use", "--label", label,
            "--profile", str(profile)]
    subprocess.run(argv, cwd=ROOT, check=True)
    path = HERE / label / "proof.json"
    proof = read(path)
    argv = proof["compile_argv"]
    require(proof["round"] == 276 and proof["arm"] == arm and proof["mode"] == "fresh-use" and
            argv.count(WEAK_WARNING) == 1 and argv.index(WEAK_WARNING) > 0 and
            argv[argv.index(WEAK_WARNING) - 1] == "-mllvm" and
            "-Werror=backend-plugin" in argv and "-Werror=profile-instr-out-of-date" in argv and
            "-Werror=profile-instr-unprofiled" in argv and proof["compile_returncode"] == 0 and
            proof["compile_log_sha256"] == sha(path.parent / "compile.log"),
            f"最终重编未启用严格弱链接计数诊断 {arm}")
    require(proof["passed"] and proof["profile_sha256"] == sha(profile) and sha(proof["exe"]) == proof["exe_sha256"]
            and all(proof[key] == digest for key, digest in expected_source.items()),
            f"最终独立构建回执变化 {arm}")
    return path


def changed_records(installed, collected):
    # C++ 模板及弱链接符号在 LLVM 中可能不报旧剖面告警。用两个独立插桩映像的
    # 同名控制流键做差，不能从编译成功推断匹配，也不允许扩大到其他定义。
    stock, candidate = (collected[arm][0] for arm in ARMS)
    records = {identity(block): block for block in installed}
    require(len(records) == len(installed) == 1470, "正式剖面存在重复或缺失记录")
    names = [name for name, _ in records if digest(name) == SOLVE_NAME_SHA]
    require(len(names) == 1 and names[0].startswith(SOLVE_PREFIX), "未识别实际启用的 solve<true> 唯一实例")
    solve = names[0]
    key = (solve, 1032767775231621166)
    require(key in records and digest(records[key]) == SOLVE_RECORD_SHA and
            int(records[key].splitlines()[4]) == 308 and stock.get(key) == records[key],
            "原 solve<true> 的定义、插桩计数或间接调用目标不一致")
    # 闭包必须位于完整的 solve<true> 特化内。仅相同尾部或相同 CFG 哈希不足以定位闭包。
    prefix = "_ZZ" + solve[2:] + "E"

    def closure(name):
        symbol = name.removeprefix(SOURCE.as_posix() + ";")
        return symbol.startswith(prefix) and re.fullmatch(r"NK?Ul[A-Za-z0-9_]+_cl[A-Za-z0-9_]+",
                                                        symbol[len(prefix):]) is not None

    family = {pair for pair in records if pair == key or closure(pair[0])}
    require(len(family) == 7 and all(records[pair] == stock.get(pair) for pair in family),
            "原版插桩没有完整复现 solve<true> 及六个闭包的独立计数")
    require(stock.keys() <= records.keys(), "原版插桩中还有正式剖面未包含的控制流")
    old_only, new_only = stock.keys() - candidate.keys(), candidate.keys() - stock.keys()
    require(key in old_only, "未实测到目标 solve<true> 控制流变化，禁止替换计数")
    changes, dormant = {}, []
    for old in sorted(old_only):
        name = old[0]
        require(old in family and sum(pair[0] == name for pair in records) == 1,
                f"出现模板作用域以外的移除或变化 {old}")
        forms = [pair for pair in candidate if pair[0] == name]
        if not forms and closure(name):
            # 候选中不再有独立的闭包记录。原剖面仍可能用于其他编译单元，故保留其原值。
            dormant.append({"function": name, "formal_hash": old[1], "record_sha256": digest(records[old])})
            continue
        require(len(forms) == 1 and forms[0] in new_only and forms[0][1] > 0,
                f"候选中未找到唯一同名新定义 {old}")
        changes[old] = forms[0]
    extra = sorted(new_only - set(changes.values()))
    added = []
    for name, cfg in extra:
        symbol = name.removeprefix(SOURCE.as_posix() + ";")
        # 上轮保留的触发函数允许独立出现。新增闭包按整个模板特化和完整符号绑定。
        inherited = symbol.startswith(HELPER_PREFIX + "dyRK")
        require((closure(name) or inherited) and cfg > 0 and
                not any(n == name for n, _ in records) and
                sum(n == name for n, _ in candidate) == 1 and
                (not inherited or not any(HELPER_PREFIX in n for n in added)),
                f"候选新增记录不属于本轮模板闭包或保留的触发函数 {name}")
        added.append(name)
    require(key in changes and len(changes) + len(added) == len(new_only) and
            len(changes) + len(dormant) == len(old_only), "控制流差异未完整归类")
    return changes, added, dormant


def main():
    verify_inputs()
    script_digest = sha(Path(__file__))
    builder_digest = sha(BUILDER)
    require(sha(TRAIN) == TRAIN_SHA and sha(PUBLIC) == PUBLIC_SHA, "独立训练或公开测评证明变化")
    train, public = read(TRAIN), read(PUBLIC)
    public_models = {(Path(j["entry"]["input"]).name, j["entry"]["sha256"]) for j in public["jobs"]}
    train_models = {(Path(j["path"]).name, j["sha256"]) for j in train["jobs"]}
    require(len(public_models) == 91 and len(train_models) == len(train["jobs"]) == 20 and
            all(not {x[i] for x in public_models} & {x[i] for x in train_models} for i in (0, 1)),
            "合成训练和固定公开模型有重叠")
    initial = HERE / "strict-candidate"
    prior = read(initial / "proof.json")
    stock_strict = read(HERE / "strict-stock/proof.json")
    require(stock_strict["round"] == prior["round"] == 276 and stock_strict["arm"] == "stock" and
            stock_strict["mode"] == prior["mode"] == "strict" and stock_strict["passed"] and
            stock_strict["normalized_stock_match"] and prior["arm"] == "candidate" and prior["passed"] and
            stock_strict["formal_compile_argv"] == prior["formal_compile_argv"] and
            all(receipt["locked_inputs"][str(BUILDER)] == builder_digest for receipt in (stock_strict, prior)),
            "严格编译原版或候选与冻结回执不符")
    profile_args = {arg.split("=", 1)[1] for arg in prior["formal_compile_argv"] if arg.startswith("-fprofile-use=")}
    require(len(profile_args) == 1, "实际正式 C++ 编译剖面选择变化")
    installed_path = Path(next(iter(profile_args)))
    installed_sha = sha(installed_path)
    require(prior["locked_inputs"][str(installed_path)] == installed_sha == PROFILE_SHA, "原正式 PGO 计数散列变化")
    llvm_profdata = Path(prior["formal_compile_argv"][0]).with_name("llvm-profdata.exe")
    require(sha(llvm_profdata) == train["merge_tool_sha256"], "LLVM 计数工具变化")
    installed = profile_blocks(llvm_profdata, installed_path)
    expected_sources = {arm: dict.fromkeys(SOURCE_PINS) if arm == "stock" else
                        {key: prior[key] for key in SOURCE_PINS} for arm in ARMS}
    collected = {arm: capture(arm, train, llvm_profdata, expected_sources[arm], prior) for arm in ARMS}
    changes, added, dormant = changed_records(installed, collected)
    print(f"已识别同名函数控制流变化 {len(changes)} 处，新增 {len(added)} 条，保留不再单独出现的闭包 {len(dormant)} 条", flush=True)
    trained = [select(arm, collected[arm], installed, changes, added, llvm_profdata) for arm in ARMS]
    require(trained[0][0].read_bytes() == installed_path.read_bytes(), "刷新原版剖面与正式文件字节不同")
    with ThreadPoolExecutor(max_workers=2) as pool:
        futures = [pool.submit(relink, arm, profile, expected_sources[arm])
                   for arm, (profile, _) in zip(ARMS, trained, strict=True)]
        builds = [future.result() for future in futures]
    stock = read(builds[0])
    original = ROOT / "build/release/solver.exe"
    formal, original_offsets = pe.machine_image(original)
    rebuilt, built_offsets = pe.machine_image(Path(stock["exe"]))
    same = formal == rebuilt and sorted(original_offsets) == sorted(built_offsets)
    require(same, "重训原版与正式程序的规范化机器映像不同")
    require(sha(Path(__file__)) == script_digest and sha(BUILDER) == builder_digest and
            sha(installed_path) == installed_sha and sha(TRAIN) == TRAIN_SHA and sha(original) == stock["formal_sha256"],
            "训练更新期间原证明发生变化")
    verify_inputs()
    require(sha(PUBLIC) == PUBLIC_SHA and sha(llvm_profdata) == train["merge_tool_sha256"],
            "公开计划或 LLVM 工具变化")
    final = HERE / "matched-build-proof.json"
    save(final, {"round": 276, "role": "matched_isolated_pgo_builds", "passed": True,
                 "training_plan_sha256": TRAIN_SHA, "original_profile_sha256": installed_sha,
                 "disjoint_public_plan_sha256": PUBLIC_SHA,
                 "refresh_script_sha256": script_digest, "build_script_sha256": builder_digest,
                 "strict_mismatches": {}, "strict_missing_profile": False, "strict_candidate_passed": True,
                 "fixed_inputs_sha256": {str(path): value for path, value in FIXED.items()},
                 "generated_cfg_changes": [{"function": old[0], "formal_hash": old[1],
                                            "trained_hash": new[1]} for old, new in changes.items()],
                 "added_functions": added, "changed_function_count": len(changes),
                 "retained_inactive_closures": dormant, "fresh_weak_warning": WEAK_WARNING,
                 "stock_profile_byte_identical": True, "verified_stock_template_records": 7,
                 "strict_diagnostic": {"path": str(initial / "proof.json"), "sha256": sha(initial / "proof.json")},
                 "training_proofs": {arm: {"path": str(proof), "sha256": sha(proof)}
                                     for arm, (_, proof) in zip(ARMS, trained, strict=True)},
                 "builds": {arm: {"path": str(path), "sha256": sha(path), "exe": read(path)["exe"],
                                  "exe_sha256": read(path)["exe_sha256"]}
                            for arm, path in zip(ARMS, builds, strict=True)},
                 "refreshed_stock_matches_formal_pe_normalized": same,
                 "official_base": str(original), "official_sha256": stock["formal_sha256"]})
    print(f"匹配构建 {sha(final)}，刷新后原版的正式 PE 等价 {same}", flush=True)


if __name__ == "__main__":
    main()
