"""第 273 轮隔离测试。一次编译，分别运行二幂夹具和全部原有内核回归。"""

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
SOURCE = HERE.parent / "source/ipm.cpp"
FIXTURE = HERE / "radix_fixture.cpp"
PINS = {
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
    text = SOURCE.read_text(encoding="utf-8")
    for name in ("kkt_radix_scale", "kkt_radix_scaled"):
        require(text.count(name + "(") >= 2, f"候选缺少函数或应用位置 {name}")
    expected = read(PRIOR / "results.json")
    require(expected["passed"] is True and len(expected["details"]) == expected["cases"] == 187,
            "原有 187 个用例未完整绑定")
    prior = read(PRIOR / "proof.json")
    require(prior["passed"] is True, "参考内核构建未通过")
    destination.mkdir(exist_ok=False)
    # 仅替换入口声明并增加独立夹具分支，保留全部原回归内容及断言。
    entry = b"int main() {"
    original = TEST.read_bytes()
    require(original.count(entry) == 1, "原有内核入口无法唯一定位")
    dispatch = (FIXTURE.read_bytes().rstrip() + b"\n\nint main(int argc, char** argv) {\n"
                b'  if (argc == 2 && std::string_view(argv[1]) == "--radix-fixture") return radix_fixture::run();')
    harness = destination / TEST.name
    harness.write_bytes(original.replace(entry, dispatch))
    require(harness.read_bytes().replace(dispatch, entry) == original, "原有回归断言发生变化")
    overlay = destination / "overlay.json"
    save(overlay, {"version": 0, "case-sensitive": False, "use-external-names": False,
                   "roots": [{"type": "file", "name": path.as_posix(), "external-contents": content.as_posix()}
                             for path, content in ((ROOT / "src/ipm.cpp", SOURCE), (TEST, harness))]})
    def adapt(key):
        args = prior[key]["argv"]
        values = [arg.replace(OLD.as_posix(), destination.as_posix()) for arg in args]
        require(sum(a != b for a, b in zip(args, values, strict=True)) == {"compile": 4, "link": 3, "test": 1}[key],
                "构建参数目录覆盖数量不符")
        return values

    compiler, linker, test = (adapt(key) for key in ("compile", "link", "test"))
    require(compiler[1:3] == ["-ivfsoverlay", overlay.as_posix()] and compiler[-1] == TEST.as_posix() and
            test == [(destination / "test_ipm_kernel.exe").as_posix()], "构建或调用入口不符")
    environment = dict(os.environ)
    settings = {"OPENBLAS_NUM_THREADS": "1", "OMP_NUM_THREADS": "1", "MKL_NUM_THREADS": "1",
                "BLIS_NUM_THREADS": "1", "TEMP": str(destination), "TMP": str(destination)}
    environment.update(settings)
    inputs = [*PINS, SOURCE, FIXTURE, harness, overlay, Path(__file__).resolve(), Path(compiler[0])]
    inputs += [RELEASE / arg for arg in linker if not arg.startswith("-") and arg.endswith((".a", ".obj"))
               and not arg.startswith(destination.as_posix() + "/")]
    locked = {str(path): sha(path) for path in dict.fromkeys(inputs)}
    proof = {"round": 273, "role": "isolated_component_regression", "scored": False, "passed": False,
             "candidate_source_sha256": source_sha, "isolated_test_source_sha256": sha(harness),
             "fixture_sha256": sha(FIXTURE), "locked_inputs": locked, "settings": settings}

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
        require(TEST.as_posix() in contents and (ROOT / "tests/../src/ipm.cpp").as_posix() in contents,
                "依赖文件缺失原测试或 KKT 代码")
        proof["deps_sha256"] = sha(deps)
        require(invoke("link", linker), "内核链接失败")
        proof["executable_sha256"] = sha(Path(test[0]))
        direct = invoke("fixture", [*test, "--radix-fixture"])
        regression = invoke("test", test)
        require(sha(Path(test[0])) == proof["executable_sha256"], "测试过程中可执行文件发生变化")
        require(all(sha(Path(name)) == digest for name, digest in locked.items()), "测试过程中输入发生变化")
        if direct:
            result = read(destination / "fixture.stdout")
            proof["fixture_result"] = result
            modes = result["modes"]
            require(result["passed"] is True and result["binary64_exponents"] == 2098
                    and [row["mode"] for row in modes] == ["nearest", "upward", "downward", "toward_zero"]
                    and all(row["valid_norms"] == 4198 and row["invalid_norms"] == 6 and
                            row["finite_bit_matches"] + row["numerical_failure_matches"] == 8921 and
                            row["signed_zeros"] == 450 and row["subnormal_results"] > 0 and
                            row["numerical_failure_matches"] > 0 for row in modes), "二幂检查覆盖不完整")
        if regression:
            results = read(destination / "test.stdout")
            proof["test_result"] = {key: value for key, value in results.items() if key != "details"}
            require(results == expected, "原有 187 项回归的名称、分组、顺序或计数发生变化")
        require(direct and regression, "二幂夹具或原有内核回归未通过")
        proof["passed"] = True
    finally:
        save(destination / "proof.json", proof)
        print(json.dumps({key: proof[key] for key in ("passed", "candidate_source_sha256", "fixture_result", "test_result")
                          if key in proof}, ensure_ascii=False), flush=True)


if __name__ == "__main__":
    main()
