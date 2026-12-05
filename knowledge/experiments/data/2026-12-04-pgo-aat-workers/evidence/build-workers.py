"""用原训练计数对生成 AAT worker 执行隔离 USE 构建。"""
from collections import Counter
from hashlib import file_digest
from importlib.util import module_from_spec, spec_from_file_location
from pathlib import Path
import json
import re
import subprocess
import time

WORK = Path(__file__).resolve().parent
ROOT = WORK.parents[1]
RELEASE = ROOT / "build/release"
OLD = WORK.with_name("solver-r228-20261204")
DATA = ROOT / "knowledge/experiments/data/2026-12-04-solver-ir-pgo"
OFFICIAL = DATA/"evidence/production-adoption/manifest.json"
BUILD = WORK/"build"
FILENAME = "solver-cholmod-aat/cholmod_l_super_numeric.c"
PROFILE = WORK/"worker-mapped.profdata"
TOOL = ROOT/".tools/llvm-mingw-20261006-ucrt-x86_64/bin/llvm-profdata.exe"
CONTROL = OLD/"root-reproduction-path-map/build"


def sha(path):
    with Path(path).open("rb") as stream:
        return file_digest(stream, "sha256").hexdigest()


def load(path):
    return json.loads(path.read_text(encoding="utf-8-sig"))


def save(path, data):
    with path.open("x", encoding="utf-8", newline="\n") as stream:
        json.dump(data, stream, ensure_ascii=False, indent=2, allow_nan=False)
        stream.write("\n")


def module(path, name):
    spec = spec_from_file_location(name, path)
    obj = module_from_spec(spec)
    spec.loader.exec_module(obj)
    return obj


def protected_current(manifest):
    assert len(manifest["active_sources"]) == 158 and len(manifest["release_files"]) == 5
    assert all(sha(ROOT/name)==digest for name,digest in manifest["active_sources"].items())
    assert all(sha(RELEASE/name)==digest for name,digest in manifest["release_files"].items())
    assert manifest["round"] == 228 and manifest["production_adoption"] is True
    assert manifest["official_solver_sha256"] == "7b1de75dcd7bfbcb4e5833ea0278586dee9464cb4ba1eeb662cbb263973f81ae"


def prepare_profile(base):
    def dump(path):
        p = subprocess.run([TOOL,"show","--all-functions","--text",path],check=True,capture_output=True)
        assert not p.stderr
        return p.stdout.decode("utf-8").replace("\r\n","\n")

    def records(data):
        assert data.startswith(":ir\n")
        return Counter(block.strip() for block in data.removeprefix(":ir\n").split("\n\n") if block.strip())

    old_file = (OLD/"build-generate"/FILENAME).as_posix()
    new_file = (BUILD/FILENAME).as_posix()
    original = dump(base)
    original_blocks=records(original)
    assert sum(original_blocks.values()) == 1470
    expected_functions = {"rd", "rs", "cd", "cs", "zd", "zs"}
    prefix = old_file + ";"
    changed = [block for block in original_blocks if block.startswith(prefix)]
    function_names = {block.splitlines()[0].rsplit(";",1)[1] for block in changed}
    assert function_names == {f"{p}_cholmod_super_numeric_worker" for p in expected_functions}
    assert original.count(prefix) == len(changed) == 6 and new_file not in original
    rewritten = original.replace(prefix,new_file+";")
    text = WORK/"six-worker-keys.txt"
    text.write_text(rewritten,encoding="utf-8",newline="\n")
    subprocess.run([TOOL,"merge","-o",PROFILE,text],check=True,capture_output=True)
    assert records(dump(PROFILE)) == records(rewritten)
    workers={}
    for record in changed:
        head, _, cfg, _, size, _, *counts = record.splitlines()
        n = int(size)
        numbers = [int(count) for count in counts[:n]]
        workers[head.split(";")[-1]] = {"cfg_hash":cfg, "count_slots":n, "largest_counter":max(numbers)}
    proof = {
       "round":229, "passed":True, "base_profile_path":str(base), "base_profile_sha256":sha(base),
       "profile_path":str(PROFILE),"profile_sha256":sha(PROFILE), "total_records":1470,
       "renamed_private_worker_records":6, "other_records_and_value_targets_equal":True,
       "old_generated_path":old_file, "new_generated_path":new_file, "workers":workers,
       "artifacts":{str(path):sha(path) for path in (TOOL,base,PROFILE,text,OFFICIAL)},
    }
    save(WORK/"relocation-proof.json",proof)
    print("六条计数键迁移已复算，其他记录与间接目标一致。",flush=True)
    return proof


def coff(path):
    data=path.read_bytes()
    assert len(data)>20
    if data[:4] == b"\0\0\xff\xff":
        offset=8
    else:
        assert data[:2] == b"\x64\x86", path
        offset=4
    checksum = __import__("hashlib").sha256(data[:offset]+b"\0"*4+data[offset+4:]).hexdigest()
    return checksum


def native_objects(control, candidate):
    def objects(base):
        return {p.relative_to(base).as_posix():p for p in base.rglob("*.obj")}
    before, after=objects(control),objects(candidate)
    assert before.keys()==after.keys(), (sorted(before.keys()-after.keys())[:6], sorted(after.keys()-before.keys())[:6])
    changed={}
    for name in sorted(before):
        original, new = coff(before[name]),coff(after[name])
        if original!=new:
            changed[name]={"control": original, "candidate":new}
    assert set(changed)=={"CMakeFiles/solver_cholmod_aat_suffix.dir/solver-cholmod-aat/cholmod_l_super_numeric.c.obj"},changed
    return {"coff_objects":len(before),"differences_ignoring_coff_timestamp":changed}


def main():
    start=time.perf_counter()
    assert not BUILD.exists() and not PROFILE.exists()
    official=load(OFFICIAL)
    protected_current(official)
    base=ROOT/official["profile"]
    assert sha(base)==official["profile_sha256"]
    relocation=prepare_profile(base)
    trial=module(OLD/"root-reproduction.py","r228_repro")
    ref=trial.load(trial.COMPARE, trial.COMPARE_SHA, "r229_reference", sha)
    recipe=trial.load(trial.RECIPE, trial.RECIPE_SHA, "r229_recipe", sha)
    sharing=trial.load(trial.SHARING, trial.SHARING_SHA, "r229_sharing", sha)
    trial.WORK,trial.BUILD,trial.PROFILE,trial.PROFILE_SHA = WORK,BUILD,PROFILE,relocation["profile_sha256"]
    argv, dependencies=trial.configure_argv(ref,recipe)
    held=[ROOT/name for name in official["active_sources"]]
    held.extend(RELEASE/name for name in official["release_files"])
    held+= [base,PROFILE]
    with sharing.hold_readonly(held):
        recipe.run("configure",argv)
        graph=trial.check_graph(ref)
        snapshot={}
        for name in ("cholmod_l_super_numeric.c","cholmod_super_numeric.c","t_cholmod_super_numeric_worker.c"):
            paths=[folder/"solver-cholmod-aat"/name for folder in (OLD/"build-generate",RELEASE,BUILD)]
            digests=[sha(path) for path in paths]
            assert len(set(digests))==1, (name,digests)
            snapshot[name]=digests[0]
        save(WORK/"graph-proof.json",graph)
        cmd=argv[0]
        recipe.run("build",[cmd,"--build",BUILD,"--config","Release","--parallel","6"])
        objects=native_objects(CONTROL,BUILD)
        save(WORK/"object-proof.json",objects)
        test=recipe.run("ctest",[Path(cmd).with_name("ctest.exe"),"--test-dir",BUILD,"-C","Release","--output-on-failure"])
        assert "100% tests passed, 0 tests failed out of 27" in Path(test["log"]).read_text(encoding="utf-8")
        ninja=next(arg.split("=",1)[1] for arg in argv if arg.startswith("-DCMAKE_MAKE_PROGRAM:"))
        dry=recipe.run("ninja-dry",[ninja,"-C",BUILD,"-n"])
        assert "ninja: no work to do." in Path(dry["log"]).read_text(encoding="utf-8")
        protected_current(official)
    binary=BUILD/"solver.exe"
    digest=sha(binary)
    assert digest!=official["official_solver_sha256"]
    artifacts=[BUILD/name for name in ("solver.exe","build.ninja","CMakeCache.txt","CMakeFiles/rules.ninja",
                                       "solver-cholmod-aat/cholmod_l_super_numeric.c")]
    artifacts += [WORK/name for name in ("graph-proof.json","object-proof.json","relocation-proof.json","build-workers.py")]
    artifacts += list((WORK/"logs").glob("*"))
    proof=dict(round=229, passed=True, candidate_is_normal_cmake_target=True, candidate_path=str(binary), candidate_sha256=digest,
        source_root=str(ROOT), build_root=str(BUILD), changed_sources=[], candidate_source_sha256=official["active_sources"],
        candidate_cmake_options={"SOLVER_PGO_MODE":"USE","SOLVER_PGO_PROFILE":PROFILE.as_posix()}, pgo_mode="USE",
        pgo_profile_sha256=sha(PROFILE), ctest_passed=True, ctest_total=27, ninja_no_work=True,
        formal_manifest_sha256=sha(OFFICIAL), official_solver_sha256=official["official_solver_sha256"],
        graph=graph, dependencies=dependencies, generated_worker_source_sha256=snapshot,
        build_artifacts={str(path):sha(path) for path in artifacts}, elapsed_seconds=time.perf_counter()-start)
    save(WORK/"build-proof.json",proof)
    print("正常 Release 与 27 项回归完成，仅私有 AAT worker 的原生对象内容改变。",digest,flush=True)


if __name__ == "__main__":
    main()

