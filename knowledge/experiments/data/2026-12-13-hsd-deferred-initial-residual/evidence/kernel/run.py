"""第 274 轮使用候选联立头文件运行全部原有内核回归。"""

import argparse
import hashlib
import json
import os
from pathlib import Path
import subprocess
import time

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[2]
RELEASE = ROOT / "build/release"
PRIOR = ROOT / "knowledge/experiments/data/2026-12-05-hsd-first-corrector-damping/evidence/kernel"
OLD = ROOT / ".tools/solver-r266-20261205/kernel"
TEST = ROOT / "tests/test_ipm_kernel.cpp"
SOURCE = HERE.parent / "source/ipm_coupled.hpp"
ORIGINAL = ROOT / "include/solver/detail/ipm_coupled.hpp"
OVERLAY = HERE.parent / "source/overlay.json"
PINS = {
    ORIGINAL: "a68157e158469293a80a8e49864af625cebb00be7bf886efa8ad6bed6c2c7940",
    SOURCE: "5b24924f3754854f0826cab70e469b32405039d34c836ebb6b05ae3fbf44e56b",
    OVERLAY: "126470aed7f8aa8184919590712fd1c1103b397b8a14e990b85113fd9fa6256f",
    PRIOR / "proof.json": "534265bde9723c773be345b8bd8a30a511f8029c1a2b7b8ab94a06fc50319058",
    PRIOR / "results.json": "8478de62aead28845e402fd86aec917b6c8f2583de30c629f4218591990d82da",
    TEST: "019ffb960db4a16986886237754fdc3cf35f39da94a69055961216ecb4dab1fd",
    ROOT / "src/ipm.cpp": "ae6c0528b67aaa349387fa1ff2120d592fb724a2b6f6bf18fe6323bc25102aea",
}


def sha(path):
    with path.open("rb") as stream:
        return hashlib.file_digest(stream, "sha256").hexdigest()


def read(path):
    return json.loads(path.read_text(encoding="utf-8"))


def save(path, data):
    with path.open("x", encoding="utf-8", newline="\n") as stream:
        json.dump(data, stream, ensure_ascii=False, indent=2, allow_nan=False)
        stream.write("\n")


def require(ok, message):
    if not ok:
        raise ValueError(message)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--sha", help="绑定候选 C++ 源文件散列")
    parser.add_argument("--label", default="run", help="本次测试单独输出目录")
    args = parser.parse_args()
    destination = (HERE / args.label).resolve()
    require(destination.parent == HERE and destination.name == args.label, "测试输出必须位于 kernel 的直接子目录")
    for path, digest in PINS.items():
        require(sha(path) == digest, f"输入身份发生变化 {path}")
    source_sha = sha(SOURCE)
    require(not args.sha or args.sha.lower() == source_sha, "候选 C++ 源文件与指定散列不符")
    expected = read(PRIOR / "results.json")
    require(expected["passed"] is True and len(expected["details"]) == expected["cases"] == 187,
            "原有 187 个用例未完整绑定")
    prior = read(PRIOR / "proof.json")
    require(prior["passed"] is True, "参考内核构建未通过")
    destination.mkdir(exist_ok=False)
    overlay = OVERLAY
    require(read(overlay) == {"version": 0, "case-sensitive": False, "use-external-names": False,
                              "roots": [{"type": "file", "name": ORIGINAL.as_posix(),
                                         "external-contents": SOURCE.as_posix()}]}, "候选覆盖范围不符")

    def adapt(key):
        args = prior[key]["argv"]
        values = [arg.replace(OLD.as_posix(), destination.as_posix()) for arg in args]
        require(sum(a != b for a, b in zip(args, values, strict=True)) == {"compile": 4, "link": 3, "test": 1}[key],
                "构建参数目录覆盖数量不符")
        return values

    compiler, linker, test = (adapt(key) for key in ("compile", "link", "test"))
    require(compiler[2] == (destination / "overlay.json").as_posix(), "原测试覆盖文件位置不符")
    compiler[2] = overlay.as_posix()
    require(compiler[1:3] == ["-ivfsoverlay", overlay.as_posix()] and compiler[-1] == TEST.as_posix() and
            test == [(destination / "test_ipm_kernel.exe").as_posix()], "构建或调用入口不符")
    environment = dict(os.environ)
    settings = {"OPENBLAS_NUM_THREADS": "1", "OMP_NUM_THREADS": "1", "MKL_NUM_THREADS": "1",
                "BLIS_NUM_THREADS": "1", "TEMP": str(destination), "TMP": str(destination)}
    environment.update(settings)
    inputs = [*PINS, Path(__file__).resolve(), Path(compiler[0])]
    inputs += [RELEASE / arg for arg in linker if not arg.startswith("-") and arg.endswith((".a", ".obj"))
               and not arg.startswith(destination.as_posix() + "/")]
    locked = {str(path): sha(path) for path in dict.fromkeys(inputs)}
    proof = {"round": 274, "role": "isolated_component_regression", "scored": False, "passed": False,
             "candidate_source_sha256": source_sha, "isolated_test_source_sha256": sha(TEST),
             "locked_inputs": locked, "settings": settings}

    def invoke(key, command):
        start = time.perf_counter()
        completed = subprocess.run(command, cwd=RELEASE, env=environment, capture_output=True, timeout=360)
        proof[key] = {"argv": command, "returncode": completed.returncode, "elapsed": time.perf_counter() - start}
        for extension in ("stderr", "stdout"):
            path = destination / f"{key}.{extension}"
            path.write_bytes(getattr(completed, extension))
            proof[key][extension + "_sha256"] = sha(path)
        if completed.returncode:
            print(completed.stderr.decode("utf-8", "replace")[-3200:], flush=True)
        return completed.returncode == 0

    try:
        require(invoke("compile", compiler), "内核编译失败")
        deps = destination / "test_ipm_kernel.d"
        contents = deps.read_text(encoding="utf-8")
        require(ORIGINAL.as_posix() in contents and TEST.as_posix() in contents and (ROOT / "tests/../src/ipm.cpp").as_posix() in contents,
                "依赖文件缺失原测试或联立代码")
        proof["deps_sha256"] = sha(deps)
        require(invoke("link", linker), "内核链接失败")
        proof["executable_sha256"] = sha(Path(test[0]))
        regression = invoke("test", test)
        require(sha(Path(test[0])) == proof["executable_sha256"], "测试过程中可执行文件发生变化")
        require(all(sha(Path(name)) == digest for name, digest in locked.items()), "测试过程中输入发生变化")
        if regression:
            results = read(destination / "test.stdout")
            proof["test_result"] = {key: value for key, value in results.items() if key != "details"}
            require(results == expected, "原有 187 项回归的名称、分组、顺序或计数发生变化")
        require(regression, "原有内核回归未通过")
        proof["passed"] = True
    finally:
        save(destination / "proof.json", proof)
        print(json.dumps({key: proof[key] for key in ("passed", "candidate_source_sha256", "test_result")
                          if key in proof}, ensure_ascii=False), flush=True)


if __name__ == "__main__":
    main()
