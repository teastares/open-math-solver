"""以相同且独立的 20 个合成 LP 刷新两臂编译器定位的 KKT 均衡控制流记录。"""
from collections import Counter
from concurrent.futures import ThreadPoolExecutor
import json
import os
from pathlib import Path
import re
import subprocess

from build_isolated import HERE, ROOT, SOURCE, IMAGE_REVIEW, import_path, read, require, save, sha
pe = import_path(IMAGE_REVIEW, "r273_machine_image")

TRAIN = ROOT / "knowledge/experiments/data/2026-12-04-solver-ir-pgo/evidence/training/training-plan.json"
TRAIN_SHA = "bfadc4c9d3cf476cfdb7bc9cd33d60f7a822055b7de2529a27088d96448dcb21"
PUBLIC = ROOT / "knowledge/experiments/data/2026-12-05-dsyrk-beta-zero/evidence/public/plan.json"
PUBLIC_SHA = "3b9a912af671df7ba4e304b5c5ebe845463b0833dc3f19f02489af1a5fa7aa1c"
TOOLS = ROOT / ".tools/python-3.14.8/python.exe"
BUILDER = HERE / "build_isolated.py"
ARMS = ("stock", "candidate")
SOURCE_PINS = ("candidate_source_sha256", "overlay_sha256")


def profile_blocks(tool, path):
    process = subprocess.run([tool, "show", "--all-functions", "--text", path], capture_output=True,
                             timeout=90, check=True)
    text = process.stdout.decode("utf-8").replace("\r\n", "\n")
    require(not process.stderr and text.startswith(":ir\n"), "没有读到 LLVM IR 剖面")
    return [block.strip() for block in text.removeprefix(":ir\n").split("\n\n") if block.strip()]


def identity(block):
    lines = block.splitlines()
    require(lines[1] == "# Func Hash:", "无法读取 LLVM 记录键")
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
    require(receipt["round"] == 273 and receipt["role"] == "isolated_ipm_relink" and
            receipt["formal_compile_argv"] == prior["formal_compile_argv"] and
            receipt["formal_sha256"] == prior["formal_sha256"] and
            receipt["locked_inputs"][str(BUILDER)] == sha(BUILDER) and
            Path(receipt["exe"]) == generation.parent / "solver-r273.exe" and
            receipt["passed"] and receipt["arm"] == arm and receipt["mode"] == "generate" and sha(exe) == expected and
            all(receipt[key] == digest for key, digest in expected_source.items()),
            f"隔离训练程序身份变化 {arm}")
    plus = HERE / f"training-{arm}"
    plus.mkdir()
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
    require(sha(exe) == expected and all(sha(p) == d for p, d in receipt["locked_inputs"].items()),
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
    require(Counter(final) == Counter(replaced) and before_other == after_other and
            all(sha(file) == expected for file, expected in raw_profiles.items()),
            f"刷新剖面更改了所选函数以外的记录 {arm}")
    proof = plus / "proof.json"
    details = [{"function": pair[0], "formal_hash": prior[1], "trained_hash": pair[1],
                "target_record_exact_original": generated[pair] in installed}
               for prior, pair in targets.items()]
    save(proof, {"round": 273, "role": "isolated_synthetic_profile_refresh", "passed": True,
                 "arm": arm, "synthetic_only": True, "models": len(raw_profiles), "training_plan": str(TRAIN),
                 "training_plan_sha256": TRAIN_SHA, "isolated_build_proof": str(generation),
                 "isolated_build_sha256": sha(generation), "training_raw_sha256": sha(logs),
                 "per_model_profile_sha256": {path.name: value for path, value in raw_profiles.items()},
                 "profile": str(refreshed), "profile_sha256": sha(refreshed), "functions": details,
                 "added_functions": [{"function": pair[0], "trained_hash": pair[1]} for pair in added],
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
    require(proof["passed"] and proof["profile_sha256"] == sha(profile) and sha(proof["exe"]) == proof["exe_sha256"]
            and all(proof[key] == digest for key, digest in expected_source.items()),
            f"最终独立构建回执变化 {arm}")
    return path


def diagnostics(prior, initial):
    log = initial / "compile.log"
    require(sha(log) == prior["compile_log_sha256"], "严格编译日志变化")
    text = log.read_text(encoding="utf-8", errors="replace")
    # 后端的内联栈和源位置行不参与匹配。只接受确实属于计数不符或计数缺失的错误。
    failures = [line for line in text.splitlines() if re.search(r"(?:^|\s)(?:fatal )?error:", line)]
    missing = r"no profile data|[-]Wprofile-instr-unprofiled"
    require(failures and all("hash mismatch)" in line or re.search(missing, line) for line in failures),
            "存在非 PGO 严格编译错误或缺少严格编译错误")
    matches = {}
    for name, value in re.findall(r"hash mismatch\)\s+(\S+)\s+Hash = (\d+)", text):
        require(matches.setdefault(name, int(value)) == int(value), "控制流诊断的目标哈希冲突")
    require(len(matches) > 0 or re.search(missing, text), "没有刷新控制流的依据")
    return matches, bool(re.search(missing, text))


def changed_records(installed, matches, missing, collected):
    stock, candidate = (collected[arm][0] for arm in ARMS)
    keys = {identity(block) for block in installed}
    require(len(keys) == len(installed), "正式剖面存在重复记录键")
    source = SOURCE.as_posix() + ";"
    changes = {}
    for diagnostic, wanted in matches.items():
        forms = [pair for pair in keys if pair[0] == diagnostic or pair[0].rsplit(";", 1)[-1] == diagnostic]
        require(len(forms) == 1, f"无法唯一定位原剖面的目标函数 {diagnostic}")
        old = forms[0]
        new = (old[0], wanted)
        require(old[0].startswith(source) and old != new and old in stock and new in candidate and
                old not in candidate and new not in stock and old not in changes,
                f"正式、原版重训和候选重训不能对应唯一源文件中的控制流差异 {diagnostic}")
        changes[old] = new
    # 严格诊断可能只报前几个变化。对同名局部符号，交叉核验新旧生成记录键。
    for name, count in sorted(candidate.keys() - stock.keys()):
        if not name.startswith(source):
            continue
        forms = [pair for pair in stock if pair[0] == name]
        if not forms:
            continue
        require(len(forms) == 1 and forms[0] in keys and forms[0] not in candidate and
                changes.setdefault(forms[0], (name, count)) == (name, count),
                f"同名函数的控制流变化不唯一 {name}")
    names = {name for name, _ in keys | set(stock)}
    added = sorted({name for name, _ in candidate if name.startswith(source) and name not in names})
    require(matches or (missing and added), "未发现来自本轮候选的控制流变化")
    require(all(sum(pair[0] == name for pair in candidate) == 1 for name in added),
            "候选新增局部函数的记录键有歧义")
    return changes, added


def main():
    script_digest = sha(Path(__file__))
    builder_digest = sha(BUILDER)
    require(sha(TRAIN) == TRAIN_SHA and sha(PUBLIC) == PUBLIC_SHA, "独立训练或公开测评证明变化")
    train, public = read(TRAIN), read(PUBLIC)
    public_models = {(Path(j["entry"]["input"]).name, j["entry"]["sha256"]) for j in public["jobs"]}
    train_models = {(Path(j["path"]).name, j["sha256"]) for j in train["jobs"]}
    require(len(public_models) == 91 and len(train_models) == 20 and
            all(not {x[i] for x in public_models} & {x[i] for x in train_models} for i in (0, 1)),
            "合成训练和固定公开模型有重叠")
    initial = HERE / "strict-candidate"
    prior = read(initial / "proof.json")
    stock_strict = read(HERE / "strict-stock/proof.json")
    require(stock_strict["round"] == prior["round"] == 273 and stock_strict["arm"] == "stock" and
            stock_strict["mode"] == prior["mode"] == "strict" and stock_strict["passed"] and
            stock_strict["normalized_stock_match"] and prior["arm"] == "candidate" and not prior["passed"] and
            stock_strict["formal_compile_argv"] == prior["formal_compile_argv"] and
            all(receipt["locked_inputs"][str(BUILDER)] == builder_digest for receipt in (stock_strict, prior)),
            "严格编译未证实原版一致与候选剖面不符")
    matches, missing = diagnostics(prior, initial)
    profile_args = {arg.split("=", 1)[1] for arg in prior["formal_compile_argv"] if arg.startswith("-fprofile-use=")}
    require(len(profile_args) == 1, "实际正式 C++ 编译剖面选择变化")
    installed_path = Path(next(iter(profile_args)))
    installed_sha = sha(installed_path)
    require(prior["locked_inputs"][str(installed_path)] == installed_sha, "原正式 PGO 计数散列变化")
    llvm_profdata = Path(prior["formal_compile_argv"][0]).with_name("llvm-profdata.exe")
    require(sha(llvm_profdata) == train["merge_tool_sha256"], "LLVM 计数工具变化")
    installed = profile_blocks(llvm_profdata, installed_path)
    expected_sources = {arm: dict.fromkeys(SOURCE_PINS) if arm == "stock" else
                        {key: prior[key] for key in SOURCE_PINS} for arm in ARMS}
    collected = {arm: capture(arm, train, llvm_profdata, expected_sources[arm], prior) for arm in ARMS}
    changes, added = changed_records(installed, matches, missing, collected)
    trained = [select(arm, collected[arm], installed, changes, added, llvm_profdata) for arm in ARMS]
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
    final = HERE / "matched-build-proof.json"
    save(final, {"round": 273, "role": "matched_isolated_pgo_builds", "passed": True,
                 "training_plan_sha256": TRAIN_SHA, "original_profile_sha256": installed_sha,
                 "disjoint_public_plan_sha256": PUBLIC_SHA,
                 "refresh_script_sha256": script_digest, "build_script_sha256": builder_digest,
                 "strict_mismatches": matches, "strict_missing_profile": missing,
                 "added_functions": added, "changed_function_count": len(changes),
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
