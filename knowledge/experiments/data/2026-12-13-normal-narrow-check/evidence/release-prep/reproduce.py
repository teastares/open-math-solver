"""第 278 轮隔离重建。仅在反序和六阶段验收后，由负责人显式执行。

从仓库根目录运行 .tools/python-3.14.8/python.exe -B .tools/solver-r278-qualify-20261213/reproduce.py --jobs 6
需要 R230 构建收据、R276/R278 隔离源与原件和 release-prep 下的三个归档文件。
本脚本不做计时、不验收公开协议、不安装。重试必须换用新的 --run 名。
"""

from collections import Counter
import argparse
import hashlib
import importlib.util
import json
import os
from pathlib import Path
import re
import shlex
import subprocess
import sys

sys.dont_write_bytecode = True
HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
RELEASE = ROOT / "build/release"
TOOLS = ROOT / ".tools"
EVIDENCE = ROOT / "knowledge/experiments/data"
OLD = EVIDENCE / "2026-12-04-bounded-lp-verification/evidence"
OLD_HOOK = OLD / "release-prep/scoped-release.cmake"
MANIFEST = OLD / "production-adoption/manifest.json"
PREP = EVIDENCE / "2026-12-13-normal-narrow-check/evidence/release-prep"
HOOK = PREP / "scoped-release.cmake"
BASE = EVIDENCE / "2026-12-04-solver-ir-pgo/evidence/relocation/text-remap.profdata"
VERIFY = OLD / "release-prep/verification-root.profdata"
R276 = TOOLS / "solver-r276-20261213"
R278 = TOOLS / "solver-r278-20261213"
REF_EXE = R278 / "fresh-candidate/solver-r278.exe"
RECIPE = TOOLS / "solver-r228-20261204/build-pgo.py"
COMPARE = TOOLS / "solver-r214-20261204/adopt.py"
CONFIG = TOOLS / "solver-r230-20261204/release-prep/root-reproduction/configure-argv.json"
IPM = "CMakeFiles/solver_ipm_shared.dir/src/ipm.cpp.obj"
NORMAL = "CMakeFiles/solver_normal_cholesky.dir/src/normal_cholesky.cpp.obj"
NEW = {IPM: PREP / "ipm.profdata", NORMAL: PREP / "normal.profdata"}
SCOPED = {**NEW, **{f"CMakeFiles/solver_core.dir/src/{stem}.cpp.obj": VERIFY
                    for stem in ("verification", "lp_optimality")}}
OBJECTS = {IPM: R276 / "fresh-candidate/ipm.cpp.obj", NORMAL: R278 / "fresh-candidate/normal_cholesky.cpp.obj"}
VIRTUAL = {ROOT / "src/normal_cholesky.cpp": R278 / "source/normal_cholesky.cpp",
           ROOT / "include/solver/detail/ipm_coupled.hpp": R276 / "source/ipm_coupled.hpp"}
STRICT = ["-mllvm", "-no-pgo-warn-mismatch-comdat-weak=false", "-Werror=backend-plugin",
          "-Werror=profile-instr-unprofiled"]
LOCK = {
    MANIFEST: "2ef9065d68ef775b2b2e4fca192439302fa80d8ef9b2b6fe3b961e1c9d4f896c",
    OLD_HOOK: "7cbe9f9d0352563615d5f03be6f9b6177301c8fc191e54192a0d2dcec1ffee50",
    HOOK: "f21bb42c7d4411c0fdb8c2df80e215840f88d46969401476d4c04c98e6348eb1",
    BASE: "b4dcfc411f377c01b79bd34422c4a6d15321cc0de085f8f2d2da4b81c5487931",
    VERIFY: "f29cc1ab323ffbf30dd41b4be5d8c9d94ca349f757dc32ecf00966c3ab5c0783",
    NEW[IPM]: "dacdda789cdae55b1520679c80897d161d28738472d3b4e3c049146f8b2b337c",
    NEW[NORMAL]: "4039b9e7916abc319ebedf64c406e390fe4cfd565fd50516712523b925cd17fb",
    R276 / "source/ipm_coupled.hpp": "6a5ad721020743493471ee86e911e1bf3edcccc9e78278bc7fc72ba2d3ce8fac",
    R278 / "source/normal_cholesky.cpp": "f1b3b09a3146e52724b4f6500b260b857e7c3d7aba3ca9686de243139859b4bb",
    OBJECTS[IPM]: "2b956d35d6468ac2047238879997b8c5a41dcf5a0dc02f4bc5215868e6edf03e",
    OBJECTS[NORMAL]: "bee712012fab51f1d3e00a5a4aefff5284dc253af5aaa2ab4381acc3e3fd42d4",
    RECIPE: "d8e899327eccf14612588bbb2a3ec37295c0f23cc3e6df86900bb725f4cfa6d1",
    COMPARE: "e1426e4d70416b112c93fd280deae82b3583f1043f483b13658c0ace5da8f7a4",
    CONFIG: "6b86acdef9207219ed6b5876b4d6e16d67b23a47cb7b43fbd59863096a266342",
    REF_EXE: "87541c1658d2d302a7bf8e0253605119eb76630acd1a96e2a16b37569de10d9f",
}


def sha(p):
    with Path(p).open("rb") as stream:
        return hashlib.file_digest(stream, "sha256").hexdigest()


def save(p, obj):
    p.write_text(json.dumps(obj, indent=2, ensure_ascii=False) + "\n", encoding="utf-8")


def require(ok, why):
    if not ok:
        raise RuntimeError(why)


def module(p):
    require(sha(p) == LOCK[p], f"复用脚本身份错误 {p}")
    spec = importlib.util.spec_from_file_location("r278_" + p.stem.replace("-", "_"), p)
    m = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(m)
    return m


def snapshot():
    for path, expected in LOCK.items():
        require(sha(path) == expected, f"当前源、参测构建或剖面不匹配 {path}")
    old = json.loads(MANIFEST.read_bytes())
    require(len(old["active_sources"]) == 159 and len(old["release_files"]) == 5, "R230 文件清单数量不符")
    paths = {ROOT / k: d for k, d in old["active_sources"].items()}
    paths.update({RELEASE / k: d for k, d in old["release_files"].items()})
    for path, digest in paths.items():
        require(sha(path) == digest, f"原发行文件变化 {path}")
    return {str(path): {"sha256": digest, "mtime_ns": path.stat().st_mtime_ns}
            for path, digest in {**paths, **LOCK, Path(__file__): sha(__file__)}.items()}


def configure(work, recipe):
    build, overlay, wrapper = work / "build", work / "overlay.json", work / "probe.cmake"
    recipe.RUN, recipe.SOURCE, recipe.BUILD = work, ROOT, build
    recipe.LOGS, recipe.ARCHIVE_STAGE, recipe.DEPS = work / "logs", work / "extract", build / "_deps"
    deps = recipe.dependency_sources()
    save(overlay, {"version": 0, "case-sensitive": False, "use-external-names": False, "roots": [
        {"type": "file", "name": logical.as_posix(), "external-contents": physical.as_posix()}
        for logical, physical in VIRTUAL.items()]})
    # 包装层仅服务于探针。生产钩子不加载 overlay，真实源文件和 build/release 不发生交换。
    wrapper.write_text('include("' + HOOK.as_posix() + '")\n' + r"""
function(solver_probe_r278)
  get_property(targets DIRECTORY PROPERTY BUILDSYSTEM_TARGETS)
  foreach(t IN LISTS targets)
    get_target_property(kind "${t}" TYPE)
    if(kind MATCHES "^(STATIC_LIBRARY|OBJECT_LIBRARY|EXECUTABLE|SHARED_LIBRARY)$")
      target_compile_options("${t}" PRIVATE "$<$<COMPILE_LANGUAGE:CXX>:-ivfsoverlay>"
        "$<$<COMPILE_LANGUAGE:CXX>:${CMAKE_CURRENT_FUNCTION_LIST_DIR}/overlay.json>")
    endif()
  endforeach()
endfunction()
cmake_language(DEFER CALL solver_probe_r278)
""", encoding="utf-8")
    frozen = json.loads(CONFIG.read_bytes())["argv"]
    require(frozen[1:4] == ["-S", str(ROOT), "-B"] and frozen[5:7] == ["-G", "Ninja"], "配置根或生成器不符")
    argv = [frozen[0], "-S", str(ROOT), "-B", str(build), "-G", "Ninja"]
    changes = {"CMAKE_PROJECT_solver_INCLUDE": wrapper,
               **{f"FETCHCONTENT_SOURCE_DIR_{key.upper()}": Path(d["source"]) for key, d in deps.items()}}
    ninja = None
    for option in frozen[7:]:
        key, _, val = option.partition("=")
        short = key.removeprefix("-D").partition(":")[0]
        if short == "CMAKE_MAKE_PROGRAM":
            ninja = Path(val)
        if short in changes:
            val = changes.pop(short).as_posix()
        argv.append(key + "=" + val)
    require(not changes and ninja and build.is_relative_to(HERE), "遗漏隔离配置项")
    save(work / "configure-argv.json", {"argv": argv, "dependencies": deps, "wrapper_sha256": sha(wrapper),
                                        "overlay": str(overlay), "overlay_sha256": sha(overlay)})
    recipe.run("configure", argv)
    return build, overlay, ninja, Path(frozen[0])


def edges(path):
    # 沿用 R230 的逐边检查，不依赖 CMake 目标的列出顺序。
    result, current = {}, None
    for line in path.read_text(encoding="utf-8").splitlines():
        if line.startswith("build "):
            name, sep, inputs = line[6:].partition(": ")
            current = None
            if sep and (inputs.startswith(("C_COMPILER__", "CXX_COMPILER__")) or
                        name in ("solver.exe", "libsolver_normal_cholesky.a", "libsolver_ipm.a")):
                require(name not in result, f"重复编译边 {name}")
                current = result[name] = {"inputs": inputs, "FLAGS": [], "DEFINES": [], "LINK_FLAGS": []}
        elif current is not None and line.startswith("  "):
            label, _, value = line.strip().partition(" = ")
            if label in ("FLAGS", "DEFINES", "LINK_FLAGS"):
                current[label] = value.split()
    return result


def graph(build, baseline, ninja, logs, overlay=None):
    current, previous = edges(build / "build.ninja"), edges(baseline / "build.ninja")
    require(current.keys() == previous.keys() and len(current) == 534, "编译或归档、链接边发生增删")
    info = {}
    for name, item in current.items():
        before = previous[name]
        normalize = lambda vals: [x.replace(build.as_posix(), baseline.as_posix()) for x in vals]
        flags = normalize(item["FLAGS"])
        defs = normalize(item["DEFINES"])
        expected = before["FLAGS"].copy()
        expected_defs = before["DEFINES"].copy()
        if overlay and "-ivfsoverlay" in flags:
            pos = flags.index("-ivfsoverlay")
            require(flags[pos + 1] == overlay.as_posix(), f"出现非预期覆盖文件 {name}")
            del flags[pos:pos+2]
        elif overlay:
            require(name not in NEW and not name.startswith(("CMakeFiles/test_ipm_", "CMakeFiles/test_normal_")),
                    f"测试或生产目标漏掉双源覆盖 {name}")
        elif not overlay:
            require("-ivfsoverlay" not in flags, f"生产编译图不可带覆盖文件 {name}")
        if name in NEW:
            expected.extend(["-fprofile-use=" + NEW[name].as_posix(), *STRICT])
            expected_defs.append("-DSOLVER_R278_PGO_SHA256=" + LOCK[NEW[name]])
        require(flags == expected and Counter(defs) == Counter(expected_defs) and
                normalize(item["LINK_FLAGS"]) == before["LINK_FLAGS"], f"选项越界或发生遗漏 {name}: {flags}")
        if name in ("solver.exe", "libsolver_ipm.a", "libsolver_normal_cholesky.a"):
            require(item["inputs"] == before["inputs"], f"归档成员或链接输入顺序变化 {name}")
        pgo = [x for x in flags if x.startswith("-fprofile-")]
        if pgo:
            want = [BASE] + ([SCOPED[name]] if name in SCOPED else [])
            require(pgo == ["-fprofile-use=" + x.as_posix() for x in want] and
                    "-Werror=profile-instr-out-of-date" in flags, f"计数选择不符 {name}")
            info[name] = pgo
    require(len(info) == 13 and SCOPED.keys() <= info.keys(), "应有 9 个普通、2 个验证、2 个本轮编译边")
    for name, profile in SCOPED.items():
        lines = subprocess.check_output([ninja, "-C", build, "-t", "commands", name], text=True).splitlines()
        argv = [arg.replace('\\"', '"') for arg in shlex.split(lines[-1], posix=False)]
        require(argv[argv.index("-o") + 1] == name, "未取得预期编译命令")
        cc = subprocess.run([*argv, "-###"], cwd=build, capture_output=True, text=True, check=True)
        (logs / (Path(name).stem + "-cc1.log")).write_text(cc.stderr, encoding="utf-8")
        require(re.findall(r'"-fprofile-instrument-use-path=([^"]+)"', cc.stderr) == [profile.as_posix()],
                f"Clang 最终剖面不符 {name}")
    return {"compile_edges": len(current)-3, "profile_edges": info, "clang_checked": list(SCOPED),
            "graph_sha256": sha(build / "build.ninja"), "original_graph_sha256": sha(baseline / "build.ninja")}


def compare_objects(build):
    def digest(path):
        buf = path.read_bytes()
        require(len(buf) >= 20 and buf[:2] == b"\x64\x86", f"非 x86-64 COFF 文件 {path}")
        return hashlib.sha256(buf[:4] + bytes(4) + buf[8:]).hexdigest()
    return {name: {"measured": sha(old), "rebuilt": sha(build / name), "normalized": digest(build / name),
                   "timestamp_only": digest(old) == digest(build / name)}
            for name, old in OBJECTS.items()}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--jobs", type=int, default=6)
    parser.add_argument("--run", default="probe")
    args = parser.parse_args()
    require(HERE.parent == TOOLS and 1 <= args.jobs <= 64 and re.fullmatch(r"probe(?:-[a-z0-9]+)?", args.run),
            "请在指定 .tools 路径运行，使用合法的 --jobs 和 --run")
    work = HERE / args.run
    before = snapshot()
    work.mkdir(exist_ok=False)
    logs = work / "logs"
    logs.mkdir()
    tmp = work / "tmp"
    tmp.mkdir()
    os.environ.update(TEMP=str(tmp), TMP=str(tmp), PYTHONDONTWRITEBYTECODE="1")
    save(work / "inputs.json", before)
    recipe, ref = module(RECIPE), module(COMPARE)
    try:
        build, overlay, ninja, cmake = configure(work, recipe)
        checked = graph(build, RELEASE, ninja, logs, overlay)
        save(work / "graph-proof.json", checked)
        recipe.run("build", [cmake, "--build", build, "--config", "Release", "--parallel", str(args.jobs)])
        objects = compare_objects(build)
        save(work / "object-comparison.json", objects)
        pe = ref.compare_pe(REF_EXE, build / "solver.exe")
        save(work / "pe-comparison.json", pe)
        require(pe["pe_timestamp_only"] and all(v["timestamp_only"] for v in objects.values()),
                "完整 PE 或候选对象存在时间戳以外差异，请查阅比较记录")
        recipe.run("ctest", [cmake.with_name("ctest.exe"), "--test-dir", build, "-C", "Release", "--output-on-failure"])
        output = (logs / "ctest.log").read_text(encoding="utf-8", errors="replace")
        require(re.search(r"100% tests passed(?:, 0 tests failed)? out of 27\b", output)
                and len(re.findall(r"(?m)^\s*\d+/27 Test\s+#\d+:.*\bPassed\b", output)) == 27,
                "27 项 CTest 未全部通过")
        recipe.run("ninja-dry", [ninja, "-C", build, "-n"])
        require("ninja: no work to do." in (logs / "ninja-dry.log").read_text(encoding="utf-8"), "仍有待重建边")
        require(sha(build / "solver.exe") == pe["rebuilt_sha256"] and
                sha(build / "build.ninja") == checked["graph_sha256"], "验证后程序或构建图发生变化")
    finally:
        require(snapshot() == before, "探针运行期间生产输入、发行文件或候选变化")
        save(work / "preservation.json", {"preserved": True, "input_count": len(before), "snapshot": sha(work / "inputs.json")})
    proof = {"round": 278, "passed": True, "isolated_vfs": True, "production_adoption": False,
             "ctest_passed": 27, "ninja_no_work": True, "objects": objects, "pe": pe, "graph": checked,
             "receipts": {str(f.relative_to(work)): sha(f) for f in [*sorted(work.glob("*.json")), *sorted(logs.glob("*"))]}}
    save(work / "reproduction-proof.json", proof)
    print(work / "reproduction-proof.json")


if __name__ == "__main__":
    main()
