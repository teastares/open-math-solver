"""核验第 278 轮参测件、重建生产程序并验证。备份及失败树均保留在本轮隔离目录。"""
import hashlib, json, os, re, shutil, subprocess, sys, time
from pathlib import Path
import shlex
from collections import Counter

sys.dont_write_bytecode = True
import reproduce as r
from reproduce import edges, NEW, STRICT, SCOPED, BASE, LOCK, ROOT, HERE, RELEASE, require, sha, save
from backup_release import WORK, BACKUP, identity, ordinary, preflight, old

MEASURED = r.REF_EXE
CONTROL = r.PREP.parent
PROBE = HERE/"probe"
MANIFEST = WORK/"manifest.json"
LOGS = WORK/"logs"
READ = lambda x:json.loads(x.read_bytes())


def command(name, args):
    argv=[str(s) for s in args]
    save(LOGS/(name+"-command.json"),argv)
    print(name,flush=True)
    log=LOGS/(name+".log")
    with log.open("xb") as out:
        proc=subprocess.run(argv,cwd=ROOT,stdout=out,stderr=subprocess.STDOUT,timeout=1200)
    text=log.read_text(encoding="utf-8",errors="replace")
    require(proc.returncode==0, f"{name} 失败 {text[-900:]}")
    return text


def inspect_cache(loc,hook):
    items={}
    for line in (loc/"CMakeCache.txt").read_text(encoding="utf-8").splitlines():
        if "=" in line and not line.startswith(("#","//")):
            key,value=line.split("=",1)
            items[key.split(":",1)[0]]=value
    require(Path(items["CMAKE_HOME_DIRECTORY"])==ROOT and Path(items["CMAKE_CACHEFILE_DIR"])==RELEASE and
            items["CMAKE_BUILD_TYPE"]=="Release" and items["SOLVER_PGO_MODE"]=="USE" and
            items["FETCHCONTENT_FULLY_DISCONNECTED"]=="ON" and Path(items["SOLVER_PGO_PROFILE"])==r.BASE and
            Path(items["CMAKE_PROJECT_solver_INCLUDE"])==hook, "发行配置发生变化")
    tools=[Path(items[k]).resolve(strict=True) for k in ("CMAKE_COMMAND","CMAKE_MAKE_PROGRAM")]
    require(all(x.is_relative_to(ROOT/".tools") for x in tools),"工具路径不符")
    return tools


def replace_copy(src,dst,expect,old_digest,slot,stamp=None):
    require(sha(src)==expect and sha(dst)==old_digest and not slot.exists(),"替换前身份不符")
    ordinary(src)
    ordinary(dst)
    ordinary(slot.parent)
    shutil.copyfile(src,slot)
    if stamp is not None:
        os.utime(slot,ns=(stamp,stamp))
    require(sha(slot)==expect and sha(dst)==old_digest,"准备期间文件有变化")
    os.replace(slot,dst)
    require(sha(dst)==expect, "替换内容不符")


def verify_sources(expected):
    for name,digest in expected.items():
        require(sha(ROOT/name)==digest,"源文件不符 "+name)
    for path,expected_sha in r.LOCK.items():
        require(sha(path)==expected_sha,"已锁定的参测输入有变化 "+str(path))


def main():
    require(not MANIFEST.exists() and sha(HERE/"reproduce.py")=="54dd88212bd55932857074f28f6a75d01e0aaf8cc6482f22d3cdead2915e0040",
            "隔离探针版本不符或已采用")
    preflight()
    intent=READ(WORK/"intent.json")
    require(sha(HERE/"backup_release.py")==intent["backup_tool_sha256"]=="c456adfb32c2c5db530fcc4bda4f5d4d132f02311a11a4b35f7b4048b150a722",
            "备份脚本不符")
    require(identity(RELEASE)==intent["release_id"] and identity(BACKUP)==intent["backup_id"] and
            BACKUP.resolve()==ROOT/".tools/solver-r278-qualify-20261213/adoption/previous-release" and
            RELEASE.resolve()==ROOT/"build/release" and WORK.resolve()==HERE/"adoption","备份或工作目录变化")
    for name,digest in old["release_files"].items():
        require(sha(BACKUP/name)==digest==sha(RELEASE/name),"原发行件变化")
    receipt=READ(PROBE/"reproduction-proof.json")
    require(receipt["passed"] and receipt["ctest_passed"]==27 and receipt["ninja_no_work"]
            and receipt["pe"]["pe_timestamp_only"] and receipt["pe"]["measured_sha256"]==sha(MEASURED)
            and all(sha(PROBE/k)==v for k,v in receipt["receipts"].items()),"隔离重建证明不符")
    gate=READ(CONTROL/"release/official/results/closeout.json")
    require(gate["candidate_sha256"]==sha(MEASURED)==intent["measured_sha256"]
            and gate["release_gate_pass"] and gate["valid_processes"] and gate["goal_achieved"]
            and READ(CONTROL/"paired-confirmation-proof.json")["both_batches_passed"],"发布前条件不满足")
    exposed=dict(old["active_sources"])
    for path,source in r.VIRTUAL.items():
        key=path.relative_to(ROOT).as_posix()
        item=intent["sources"][key]
        require(item["before"]==sha(path)==sha(WORK/"original"/key)==exposed[key] and
                item["after"]==sha(source) and item["mtime"]==path.stat().st_mtime_ns,"正式源发生并发变化")
        exposed[key]=item["after"]
    cmake,ninja=inspect_cache(RELEASE,r.OLD_HOOK)
    ref=r.module(r.COMPARE)
    LOGS.mkdir(exist_ok=False)
    require("ninja: no work to do." in command("before",[ninja,"-C",RELEASE,"-n"]), "既有发行树需要构建")
    changed=[]
    modified_build=False
    try:
        for path,source in r.VIRTUAL.items():
            key=path.relative_to(ROOT).as_posix()
            item=intent["sources"][key]
            changed.append((path,key,item))
            replace_copy(source,path,item["after"],item["before"],WORK/("staged-"+path.name))
        verify_sources(exposed)
        modified_build=True
        command("configure",[cmake,"-S",ROOT,"-B",RELEASE,"-DCMAKE_PROJECT_solver_INCLUDE:FILEPATH="+r.HOOK.as_posix()])
        require(inspect_cache(RELEASE,r.HOOK)==[cmake,ninja], "工具绑定不符")
        graph_proof=graph(RELEASE,BACKUP,ninja,LOGS)
        require("-ivfsoverlay" not in (RELEASE/"build.ninja").read_text(encoding="utf-8"),"正式构建有隔离源覆盖")
        save(WORK/"release-graph-proof.json",graph_proof)
        out=command("build",[cmake,"--build",RELEASE,"--config","Release","--parallel","6"])
        require(not any(word in out.lower() for word in ("hash mismatch","profile data may be out of date",
                "profile-instr-unprofiled]","profile-instr-out-of-date]")), "剖面计数出现失配")
        objects=r.compare_objects(RELEASE)
        save(WORK/"objects.json",objects)
        binary=RELEASE/"solver.exe"
        pe=ref.compare_pe(MEASURED,binary)
        save(WORK/"release-pe-comparison.json",pe)
        require(all(v["timestamp_only"] for v in objects.values()) and pe["pe_timestamp_only"]
                and pe["rebuilt_normalized_sha256"]==receipt["pe"]["rebuilt_normalized_sha256"],
                "重建对象或正式程序未复现参测件")
        original_mtime=binary.stat().st_mtime_ns
        shutil.copy2(binary,WORK/"rebuilt-solver.exe")
        # 保留独立重建件，正式输出使用同一参测字节并保留构建生成的时间戳。
        replace_copy(MEASURED,binary,gate["candidate_sha256"],pe["rebuilt_sha256"],WORK/"verified-solver.exe",original_mtime)
        tests=command("ctest",[cmake.with_name("ctest.exe"),"--test-dir",RELEASE,"-C","Release","--output-on-failure"])
        require(re.search(r"100% tests passed(?:, 0 tests failed)? out of 27\b",tests)
                and len(re.findall(r"(?m)^\s*\d+/27 Test\s+#\d+:.*\bPassed\b",tests))==27,"未通过全部 CTest")
        require("ninja: no work to do." in command("ninja-dry",[ninja,"-C",RELEASE,"-n"]), "仍有待重建项")
        verify_sources(exposed)
        files={name:sha(RELEASE/name) for name in old["release_files"]}
        require(files["solver.exe"]==gate["candidate_sha256"] and files["build.ninja"]==graph_proof["graph_sha256"]
                and all(sha(BACKUP/k)==v for k,v in old["release_files"].items()),"最终正式文件不符")
        report=dict(round=278,passed=True,production_adoption=True,active_sources=exposed,release_files=files,
                    official_solver_sha256=files["solver.exe"],official_graph_sha256=files["build.ninja"],
                    previous_active_sources=old["active_sources"],previous_release_files=old["release_files"],
                    previous_manifest_sha256=sha(r.MANIFEST),cmake_default_pgo_mode="OFF",release_cmake_pgo_mode="USE",
                    profile=r.BASE.relative_to(ROOT).as_posix(),profile_sha256=sha(r.BASE),
                    scoped_hook=r.HOOK.relative_to(ROOT).as_posix(),scoped_hook_sha256=sha(r.HOOK),
                    scoped_profiles={k.relative_to(ROOT).as_posix():sha(k) for k in r.SCOPED.values()},
                    scoped_compile_edges=graph_proof["profile_edges"],pe_comparison=pe,official_goal_achieved=gate["goal_achieved"],
                    official_report_sha256=sha(CONTROL/"release/official/results/closeout.json"),
                    standard_tests=27,ninja_no_work=True,intent_sha256=sha(WORK/"intent.json"),
                    root_isolation_receipt_sha256=sha(PROBE/"reproduction-proof.json"),
                    script_sha256=sha(Path(__file__)),original_inventory_sha256=intent["inventory_sha256"])
        save(MANIFEST,report)
        print("正式版已逐字节核对，27 项回归通过",files["solver.exe"],flush=True)
    except BaseException as exc:
        save(WORK/"failure.json",dict(error=repr(exc)))
        # 保留失败构建，只恢复本次换入且身份未变的源文件。
        for path,key,item in reversed(changed):
            if sha(path)==item["after"]:
                replace_copy(WORK/"original"/key,path,item["before"],item["after"],WORK/("restore-"+path.name),item["mtime"])
        if modified_build:
            failed=WORK/"failed-release"
            require(identity(RELEASE)==intent["release_id"] and identity(BACKUP)==intent["backup_id"]
                    and RELEASE.resolve()==ROOT/"build/release" and failed.resolve()==HERE/"adoption/failed-release"
                    and BACKUP.resolve()==HERE/"adoption/previous-release" and not failed.exists(),"回退目录不符")
            os.rename(RELEASE,failed)
            os.rename(BACKUP,RELEASE)
        preflight()
        save(WORK/"rollback.json",dict(verified=True))
        raise


def graph(build, baseline, ninja, logs, overlay=None):
    current, previous = edges(build / "build.ninja"), edges(baseline / "build.ninja")
    require(current.keys() == previous.keys() and len(current) == 534, "编译或归档、链接边发生增删")
    info = {}
    for name, item in current.items():
        before = previous[name]
        normalize = lambda vals: vals  # 备份中的原图仍使用真实发行目录。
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



if __name__=="__main__":
    main()
