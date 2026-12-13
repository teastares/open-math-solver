"""第 275 轮同进程原版与候选无穷范数触发对照。先执行同目录下的 run.py。"""

import argparse
import os
from pathlib import Path
import subprocess
import time

from run import HERE, ROOT, RELEASE, SOURCE, OVERLAY, ORIGINAL, PINS, require, read, save, sha


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--label", default="direct")
    args = parser.parse_args()
    destination = (HERE / args.label).resolve()
    require(destination.parent == HERE and destination.name == args.label, "工作目录越界")
    kernel = HERE / "run/proof.json"
    proof = read(kernel)
    require(proof["round"] == 275 and proof["passed"] is True and proof["test_result"]["cases"] == 187
            and proof["candidate_source_sha256"] == sha(SOURCE) and proof["locked_inputs"][str(OVERLAY)] == sha(OVERLAY),
            "候选原有内核回归身份不一致")
    for path, digest in PINS.items():
        require(sha(path) == digest, f"参考输入发生变化 {path}")
    destination.mkdir(exist_ok=False)
    original = destination / "original.hpp"
    original.write_bytes(ORIGINAL.read_bytes())
    require(sha(original) == PINS[ORIGINAL], "原头文件复制不一致")
    source = HERE / "compare.cpp"
    binary = destination / "compare.exe"
    deps = destination / "compare.d"
    implementation = [ROOT / "include/solver/detail" / name for name in ("ipm_profile.hpp", "fma_axpy.hpp")]
    compiler = Path(proof["compile"]["argv"][0])
    command = [str(compiler), "-ivfsoverlay", OVERLAY.as_posix(), "-I" + destination.as_posix(),
               "-I" + (ROOT / "include").as_posix(), "-O3", "-DNDEBUG", "-std=c++20",
               "-DSOLVER_HSD_PACKED_DIRECTION", "-Wall", "-Wextra", "-Wpedantic", "-static",
               "-MD", "-MF", deps.as_posix(), source.as_posix(), "-o", binary.as_posix()]
    inputs = [*PINS, original, source, Path(__file__).resolve(), HERE / "run.py", kernel, compiler, *implementation]
    locked = {str(path): sha(path) for path in inputs}
    environment = dict(os.environ, TEMP=str(destination), TMP=str(destination))
    result = {"round": 275, "role": "isolated_fgmres_trigger", "scored": False, "passed": False,
              "candidate_source_sha256": sha(SOURCE), "production_source_sha256": sha(ORIGINAL), "locked_inputs": locked}

    def execute(key, argv):
        start = time.perf_counter()
        process = subprocess.run(argv, cwd=RELEASE, env=environment, capture_output=True, timeout=180)
        result[key] = {"argv": argv, "returncode": process.returncode, "elapsed": time.perf_counter() - start}
        for field in ("stdout", "stderr"):
            target = destination / f"{key}.{field}"
            target.write_bytes(getattr(process, field))
            result[key][field + "_sha256"] = sha(target)
        if process.returncode:
            print(process.stderr.decode("utf-8", "replace")[-4000:], flush=True)
            raise ValueError(f"执行失败 {key}")

    try:
        execute("compile", command)
        require(all(path.as_posix() in deps.read_text(encoding="utf-8")
                    for path in (source, original, ORIGINAL, *implementation)), "新旧头文件依赖未完整绑定")
        result["deps_sha256"] = sha(deps)
        result["executable_sha256"] = sha(binary)
        execute("test", [str(binary)])
        require(sha(binary) == result["executable_sha256"] and all(sha(Path(path)) == digest
                for path, digest in locked.items()), "测试运行中输入发生变化")
        details = read(destination / "test.stdout")
        trials = details["trials"]
        standard = {trial["case"] for trial in trials if trial["maxima"] is False}
        require(details["passed"] is True and len(trials) == details["cases"] == 16 and len(standard) == 8
                and details["rotation_checks"] == 12 and details["helper_budget_prefixes"] >= 3
                and {(trial["case"], trial["maxima"]) for trial in trials} ==
                    {(name, flag) for name in standard for flag in (False, True)}
                and all(row["budget_prefixes"] == row["callbacks"].count("B") > 0 for row in trials)
                and sum(row["budget_prefixes"] for row in trials) == details["budget_prefixes"],
                "直接对照或预算中断覆盖不完整")
        result["cases"] = details["cases"]
        result["rotation_checks"] = details["rotation_checks"]
        result["helper_budget_prefixes"] = details["helper_budget_prefixes"]
        result["budget_prefixes"] = details["budget_prefixes"]
        result["passed"] = True
    finally:
        save(destination / "proof.json", result)
        print({key: result.get(key) for key in ("passed", "cases", "budget_prefixes")}, flush=True)


if __name__ == "__main__":
    main()
