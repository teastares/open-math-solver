"""构建并运行 R278 的逐位回代验证。从仓库根目录执行。"""

from concurrent.futures import ThreadPoolExecutor
import hashlib
import json
import os
from pathlib import Path
import subprocess

WORK = Path(".tools/solver-r278-20261213/kernel")
CANDIDATE = WORK / "normal_cholesky.cpp"
STOCK = Path("src/normal_cholesky.cpp")
CLANG = Path(".tools/llvm-mingw-20261006-ucrt-x86_64/bin/clang++.exe")
BUILD = Path("build/release")
DEPS = BUILD / "_deps"
OPENBLAS = Path("build/openblas/install/lib/libopenblas.a")
BASE_FLAG = [
    "-std=c++20", "-O3", "-DNDEBUG", "-Wall", "-Wextra", "-Wpedantic",
    "-ffp-model=strict", "-DEIGEN_DONT_PARALLELIZE", "-DEIGEN_MPL2_ONLY",
    "-Iinclude", "-iquote", "src", "-isystem", str(DEPS / "eigen-src")
]
for header in (
    "qdldl-src/include", "qdldl-build/include", "suitesparse-src/AMD/Include",
    "suitesparse-src/CHOLMOD/Include", "suitesparse-src/SuiteSparse_config"
):
    BASE_FLAG.extend(("-isystem", str(DEPS / header)))
HOOK_FLAG = [
    "-Damd_l_order=r278_fixture_amd_l_order",
    "-Dsolver_cholmod_aat_numeric=r278_fixture_cholmod_aat_numeric"
]
LIBS = [
    BUILD / "libsolver_cholmod_aat_suffix.a",
    DEPS / "suitesparse-build/CHOLMOD/libcholmod.a",
    DEPS / "suitesparse-build/AMD/libamd.a",
    DEPS / "suitesparse-build/COLAMD/libcolamd.a",
    DEPS / "suitesparse-build/SuiteSparse_config/libsuitesparseconfig.a",
    OPENBLAS,
    BUILD / "libsolver_multifrontal_ldl.a",
    DEPS / "qdldl-build/out/libqdldl.a",
    BUILD / "libsolver_factorhighs_kernel.a",
    OPENBLAS, BUILD / "bin/libhighs.a", BUILD / "bin/libhighs_extras.a",
    "-lpthread", "-lkernel32", "-luser32", "-lgdi32", "-lwinspool", "-lshell32",
    "-lole32", "-loleaut32", "-luuid", "-lcomdlg32", "-ladvapi32"
]
ENV = dict(os.environ, OPENBLAS_NUM_THREADS="1", OMP_NUM_THREADS="1", OPENBLAS_VERBOSE="0")


def sha256(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def invoke(name, arguments):
    argv = [str(item) for item in arguments]
    process = subprocess.run(argv, capture_output=True, env=ENV)
    stdout = process.stdout.decode("utf-8", errors="replace")
    stderr = process.stderr.decode("utf-8", errors="replace")
    log = {"argv": argv, "exit": process.returncode, "stdout": stdout, "stderr": stderr}
    (WORK / f"{name}.json").write_text(json.dumps(log, indent=2, ensure_ascii=False) + "\n", encoding="utf-8")
    if process.returncode:
        raise RuntimeError(f"{name}: {stdout}\n{stderr}")
    return log


def compile_one(name, source, flags):
    invoke(f"compile_{name}", [CLANG, *BASE_FLAG, *flags, "-c", source, "-o", WORK / f"{name}.o"])


def main():
    ENV.update(TMP=str(WORK.resolve()), TEMP=str(WORK.resolve()))
    if sha256(STOCK) != "18e76998ff91798de00c2108deb7388880a3a06adda826eea9d338e3e00f5007" or \
            sha256(CANDIDATE) != "f1b3b09a3146e52724b4f6500b260b857e7c3d7aba3ca9686de243139859b4bb":
        raise RuntimeError("第 278 轮两臂源文件指纹错误")
    results = {}
    with ThreadPoolExecutor(max_workers=4) as pool:
        work = [
            pool.submit(compile_one, "fixture_narrow", WORK / "fixture.cpp", []),
            pool.submit(compile_one, "fixture_wide", WORK / "fixture.cpp", ["-DSOLVER_R278_WIDE=1"]),
        ]
        for precision, flags in (("strict", []), ("release", ["-ffp-model=precise"])):
            work.append(pool.submit(compile_one, f"stock_{precision}", STOCK, [*HOOK_FLAG, *flags]))
            work.append(pool.submit(compile_one, f"candidate_{precision}", CANDIDATE, [*HOOK_FLAG, *flags]))
        for task in work:
            task.result()

    for precision in ("strict", "release"):
        for fixture in ("narrow", "wide"):
            arms = {}
            for arm in ("stock", "candidate"):
                identity = f"{arm}_{precision}_{fixture}"
                executable = WORK / f"{identity}.exe"
                ledger = WORK / f"{identity}.ledger.bin"
                invoke(f"link_{identity}", [CLANG, "-static", WORK / f"fixture_{fixture}.o",
                    WORK / f"{arm}_{precision}.o", *LIBS, "-o", executable])
                log = invoke(f"run_{identity}", [executable, ledger])
                arms[arm] = {"console": log["stdout"], "ledger_sha256": sha256(ledger),
                    "ledger_bytes": ledger.stat().st_size, "exe_sha256": sha256(executable)}
            left, right = arms["stock"], arms["candidate"]
            identity = f"{precision}_{fixture}"
            if not (left["ledger_sha256"] == right["ledger_sha256"] and left["console"] == right["console"] and
                    (WORK / f"stock_{identity}.ledger.bin").read_bytes() ==
                    (WORK / f"candidate_{identity}.ledger.bin").read_bytes()):
                raise RuntimeError(f"{identity}: 基线和候选的逐位比较失败")
            results[identity] = arms
            print(identity, left["console"].splitlines()[0], left["console"].splitlines()[-1],
                left["ledger_sha256"])
    proof = {"matched": True, "driver_sha256": sha256(Path(__file__)), "logs": {f.name: sha256(f) for f in sorted(WORK.glob("*.json")) if f.stem.startswith(("compile_", "link_", "run_"))}, "results": results,
        "fixture_sha256": sha256(WORK / "fixture.cpp"), "stock_source_sha256": sha256(STOCK),
        "candidate_source_sha256": sha256(CANDIDATE)}
    destination = WORK / "qualification.json"
    destination.write_text(json.dumps(proof, indent=2, ensure_ascii=False) + "\n", encoding="utf-8")
    print("qualification_sha256=", sha256(destination), sep="")


if __name__ == "__main__":
    main()
