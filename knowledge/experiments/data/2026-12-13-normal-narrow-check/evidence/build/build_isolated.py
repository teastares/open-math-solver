"""在不改动发行文件的情况下，重放第 278 轮正规方程编译和链接边。"""
import argparse
from importlib.util import module_from_spec, spec_from_file_location
from pathlib import Path
import re
import shlex
import subprocess

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
SOURCE = ROOT / "src/normal_cholesky.cpp"
SOURCE_SHA = "18e76998ff91798de00c2108deb7388880a3a06adda826eea9d338e3e00f5007"
HEADER = ROOT / "include/solver/detail/normal_cholesky.hpp"
HEADER_SHA = "12de6b769bb35f3c564b2c6ba7258a944cf1e066716abdf106dbbb2229bdc2a4"
OVERLAY = HERE / "source/overlay.json"
CANDIDATE = HERE / "source/normal_cholesky.cpp"
IPM = ROOT / ".tools/solver-r276-20261213/fresh-candidate/proof.json"
IPM_SHA = "e2cd5d5ef6dad7d843a9249361dbc802adf585fd0aae0d6f0211e3d251521c51"
EDGE = "CMakeFiles/solver_normal_cholesky.dir/src/normal_cholesky.cpp.obj"
ARCHIVE = "libsolver_normal_cholesky.a"
NINJA = ROOT / ".tools/ninja-1.13.2/ninja.exe"
HELPER = ROOT / ".tools/solver-r253-20261205/observer/build_observer.py"
IMAGE_REVIEW = ROOT / ".tools/solver-r233-20261204/relink.py"


def import_path(path, name):
    spec = spec_from_file_location(name, path)
    module = module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


formal = import_path(HELPER, "r278_formal")
require, sha, read, save = formal.require, formal.sha, formal.read, formal.save
RELEASE = formal.RELEASE


def normalized_coff(path):
    data = path.read_bytes()
    require(len(data) >= 20 and data[:2] == b"\x64\x86", f"未识别 COFF 格式 {path}")
    return data[:4] + b"\0" * 4 + data[8:]


def candidate_files():
    require(OVERLAY.is_file() and CANDIDATE.is_file(), "候选 C++ 源或覆盖清单缺失")
    expected = {"type": "file", "name": SOURCE.as_posix(), "external-contents": CANDIDATE.as_posix()}
    overlay = read(OVERLAY)
    require(overlay == {"version": 0, "case-sensitive": False, "use-external-names": False, "roots": [expected]},
            "隔离覆盖须只绑定实际 src/normal_cholesky.cpp")
    require(sha(CANDIDATE) != SOURCE_SHA, "隔离候选与正式源相同")
    return {OVERLAY: sha(OVERLAY), CANDIDATE: sha(CANDIDATE)}


def compile_argv(source_args, arm, mode, profile, obj, deps):
    argv = source_args.copy()
    slots = [i for i, value in enumerate(argv) if value.startswith("-fprofile-use=")]
    require(len(slots) == 1 and argv.count(formal.STALE_PGO) == 1 and
            argv[argv.index("-o") + 1] == EDGE and Path(argv[-1]).resolve() == SOURCE and
            all(x in argv for x in ("-O3", "-DNDEBUG")), "正式正规方程编译边变化")
    slot = slots[0]
    if mode == "generate":
        argv[slot] = "-fprofile-generate"
        argv.remove(formal.STALE_PGO)
    elif mode == "unprofiled":
        argv.pop(slot)
        argv.remove(formal.STALE_PGO)
    else:
        if mode == "fresh-use":
            argv[slot] = "-fprofile-use=" + profile.as_posix()
        argv.extend(("-mllvm", "-no-pgo-warn-mismatch-comdat-weak=false"))
        argv.extend(("-Werror=backend-plugin", "-Werror=profile-instr-unprofiled"))
    if arm == "candidate":
        argv[1:1] = ["-ivfsoverlay", str(OVERLAY)]
    for flag, path in (("-o", obj), ("-MT", obj), ("-MF", deps)):
        formal.replace_flag(argv, flag, path)
    return argv


def capture_edge(graph):
    require(sha(NINJA) == graph["ninja_tool_sha256"], "正式 Ninja 变化")
    commands = formal.command_output((NINJA, "-t", "commands", EDGE)).decode("utf-8")
    matches = [row for row in commands.splitlines() if "-o " + EDGE + " " in row]
    require(len(matches) == 1, "未找到唯一正规方程编译边")
    argv = shlex.split(matches[0], posix=False)
    require(Path(argv[0]).resolve() == Path(graph["command"][0]).resolve()
            and Path(argv[-1]).resolve() == SOURCE and "-O3" in argv and "-DNDEBUG" in argv,
            "编译器、源文件或发布配置变化")
    return argv


def link(directory, graph, obj, archive, mode, arm):
    original = graph["command"]
    require(original.count(ARCHIVE)==2 and original.count(formal.IPM)==original.count(formal.IPM_ARCHIVE)==1,
            "正式链接输入不符")
    swaps = {ARCHIVE: str(archive["path"])}
    if arm == "candidate" and mode == "fresh-use":
        pinned = read(IPM)
        swaps.update({formal.IPM: pinned["object"], formal.IPM_ARCHIVE: pinned["archive"]["path"]})
    argv = [swaps.get(arg,arg) for arg in original]
    exe, link_map = directory / "solver-r278.exe", directory / "solver.map"
    formal.replace_flag(argv, "-o", exe)
    for prefix, path in (("-Wl,-Map,", link_map), ("-Wl,--out-implib,", directory / "solver.dll.a")):
        indices = [i for i, arg in enumerate(argv) if arg.startswith(prefix)]
        require(len(indices) == 1, f"正式链接输出位置变化 {prefix}")
        argv[indices[0]] = prefix + str(path)
    if mode == "generate":
        argv.append("-fprofile-generate")
    formal.run(argv, directory / "link")
    lines = link_map.read_text(encoding="utf-8").replace("\\", "/").splitlines()
    owners = [line for line in lines if "normal_cholesky.cpp.obj:(.text" in line]
    worker = [line for line in owners if "NormalCholesky4Impl12solve_worker" in line]
    require(owners and worker and argv.count(archive["path"]) == 2 and ARCHIVE not in argv,
            "链接映射未绑定预期的正规方程对象和回代定义")
    if arm == "candidate" and mode == "fresh-use":
        require(any(Path(pinned["object"]).as_posix() + ":(.text" in line for line in lines), "IPM 对象未进入程序")
    return exe, link_map, argv


def build(arm, mode, label, profile):
    state, formal_inputs = formal.verified_formal()
    require(formal_inputs[HEADER] == HEADER_SHA and formal_inputs[SOURCE] == SOURCE_SHA,
            "生产正规方程头或源文件与已登记的正式版本不符")
    graph = state["formal_graph"]
    stock_obj = RELEASE / EDGE
    locked = {**formal_inputs, Path(__file__): sha(Path(__file__)), HELPER: sha(HELPER),
              IMAGE_REVIEW: sha(IMAGE_REVIEW), stock_obj: sha(stock_obj)}
    if arm == "candidate":
        locked.update(candidate_files())
        if mode == "fresh-use":
            require(sha(IPM)==IPM_SHA, "上次 IPM 候选收据变化")
            pinned = read(IPM)
            locked.update({IPM:IPM_SHA, Path(pinned["object"]):pinned["object_sha256"],
                           Path(pinned["archive"]["path"]):pinned["archive"]["sha256"]})
    if profile:
        require(profile == HERE / f"training-{arm}/solver.profdata", "重训剖面不属于该编译臂")
        locked[profile] = sha(profile)

    directory = HERE / label
    directory.mkdir(exist_ok=False)
    obj, deps = directory / "normal_cholesky.cpp.obj", directory / "normal_cholesky.cpp.d"
    source_args = capture_edge(graph)
    argv = compile_argv(source_args, arm, mode, profile, obj, deps)
    save(directory / "compile-command.json", argv)
    proc = subprocess.run(argv, cwd=RELEASE, capture_output=True, timeout=180)
    log = directory / "compile.log"
    log.write_bytes(proc.stdout + proc.stderr)
    proof = {"round": 278, "role": "isolated_normal_relink", "arm": arm, "mode": mode, "passed": False,
             "timed": False, "formal_sha256": graph["formal_sha256"], "formal_graph_sha256": graph["ninja_sha256"],
             "formal_source_count": state["formal_source_count"], "formal_release_count": state["formal_release_count"],
             "original_header_sha256": locked[HEADER], "original_normal_sha256": locked[SOURCE],
             "candidate_source_sha256": locked.get(CANDIDATE), "overlay_sha256": locked.get(OVERLAY),
             "formal_compile_argv": source_args, "compile_argv": argv, "compile_returncode": proc.returncode,
             "compile_log_sha256": sha(log), "profile_path": str(profile) if profile else None,
             "profile_sha256": locked.get(profile) if profile else None,
             "formal_object_sha256": locked[stock_obj], "locked_inputs": {str(p): d for p, d in locked.items()}}
    proof_path = directory / "proof.json"
    diagnostics = log.read_text(encoding="utf-8", errors="replace")
    stale = ("hash mismatch", "profile data may be out of date", "profile-instr-unprofiled")
    require(all(sha(path) == expected for path, expected in locked.items()),
            "编译期间的正式输入或隔离源变化")
    if proc.returncode or (mode in ("strict", "fresh-use") and any(x in diagnostics.casefold() for x in stale)):
        save(proof_path, proof)
        print(diagnostics, flush=True)
        return 1

    dep_text = deps.read_text(encoding="utf-8").replace("\\", "/").casefold()
    require(all(path.as_posix().casefold() in dep_text for path in (SOURCE, HEADER))
            and CANDIDATE.as_posix().casefold() not in dep_text,
            "依赖文件中的 正规方程源或头文件逻辑路径不符")
    archiver = Path(source_args[0]).with_name("llvm-ar.exe")
    archive = formal.rebuild_archive(directory, archiver, ARCHIVE, [EDGE], {EDGE:obj})
    exe, link_map, link_args = link(directory, graph, obj, archive, mode, arm)
    if arm == "stock" and mode == "strict":
        module = import_path(IMAGE_REVIEW, "r278_machine_image")
        base, base_times = module.machine_image(RELEASE / "solver.exe")
        rebuilt, times = module.machine_image(exe)
        require(normalized_coff(stock_obj) == normalized_coff(obj) and
                base == rebuilt and sorted(base_times) == sorted(times), "严格原版对象或 PE 重建出现变化")
        proof["normalized_stock_match"] = True
        proof["stock_pe_normalized_timestamp_offsets"] = sorted(times)
    require(all(sha(path) == expected for path, expected in locked.items()) and
            formal.verified_formal()[1] == formal_inputs, "隔离构建期间有输入或正式产物变化")
    proof.update(passed=True, exe=str(exe), exe_sha256=sha(exe), object=str(obj), object_sha256=sha(obj),
                 deps=str(deps), deps_sha256=sha(deps), link_argv=link_args, link_map=str(link_map),
                 link_map_sha256=sha(link_map), archive=archive)
    save(proof_path, proof)
    print(f"{label}: {sha(exe)} / {sha(proof_path)}", flush=True)
    return 0


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--arm", choices=("stock", "candidate"), required=True)
    parser.add_argument("--mode", choices=("strict", "generate", "fresh-use", "unprofiled"), default="strict")
    parser.add_argument("--label", required=True)
    parser.add_argument("--profile", type=Path)
    args = parser.parse_args()
    require(re.fullmatch(r"[a-z0-9-]+", args.label), "隔离构建标签无效")
    require(args.label == f"{'fresh' if args.mode == 'fresh-use' else args.mode}-{args.arm}",
            "标签必须对应本模式及编译臂")
    require((args.mode == "fresh-use") == bool(args.profile), "只有刷新剖面模式需要指定剖面")
    raise SystemExit(build(args.arm, args.mode, args.label, args.profile.resolve(strict=True) if args.profile else None))
