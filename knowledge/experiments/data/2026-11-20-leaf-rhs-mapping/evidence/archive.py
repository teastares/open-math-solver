"""归档第179轮正式叶消元映射与完整历史轨迹核验；只复制证据，不执行求解。"""
import argparse
import gzip
from hashlib import file_digest, sha256
import json
from pathlib import Path
from shutil import copyfileobj
import subprocess
import sys
from tempfile import TemporaryDirectory

sys.dont_write_bytecode = True
import campaign
import report

ROOT = Path(__file__).resolve().parent
REPO = campaign.REPO
NAME = "2026-11-20-leaf-rhs-mapping"
KEY_SOURCES = (
    "CMakeLists.txt", "src/ipm.cpp", "src/main.cpp", "include/solver/ipm_options.hpp",
    "src/normal_cholesky.cpp", "tests/test_ipm.cpp", "tests/test_ipm_kernel.cpp", "tests/test_cli.py",
    "scripts/benchmark.py", "scripts/compare_lp.py", "tests/test_compare_lp.py",
    "include/solver/detail/small_primal_schur.hpp", "include/solver/detail/small_primal_schur_live.hpp",
    "tests/test_small_primal_schur.cpp", "include/solver/detail/leaf_normal_cholesky.hpp",
    "include/solver/detail/leaf_normal_live.hpp", "tests/test_leaf_normal.cpp",
)
BINARY_SUFFIXES = {".exe", ".dll", ".obj", ".pdb", ".lib", ".a", ".so", ".pyc"}


def require(value, message):
    if not value:
        raise ValueError(message)


def sha(path):
    with path.open("rb") as stream:
        return file_digest(stream, "sha256").hexdigest()


def json_bytes(value):
    return (json.dumps(value, ensure_ascii=False, indent=2, allow_nan=False) + "\n").encode("utf-8")


def logical_sha(path):
    with gzip.open(path, "rb") as stream:
        return file_digest(stream, "sha256").hexdigest()


def collect():
    prior, base, protocol, compare = campaign.services(REPO)
    parent, groups, equivalent, protected = campaign.references(REPO, prior, base, protocol, compare)
    services = prior, base, protocol, compare, parent, groups, equivalent, protected
    primary = report.load_batch("public", "plan.json", "summary-reanalyzed.json", "public-guard.json", services)
    plan = protocol.read(ROOT/"plan.json")
    closeout = protocol.read(ROOT/"closeout.json")
    require(primary["summary"]["adoption_gate_pass"] is False and closeout["adoption_gate_pass"] is False
            and closeout["production_published"] is False and closeout["public_runs"] == 546
            and closeout["standard_executable"] == closeout["candidate_executable"] == primary["candidate_sha"]
            and closeout["candidate_sources"] == primary["source_sha"]
            and closeout["result_sha256"] == primary["hashes"]["summary"], "主546结项或程序身份不符")
    require(not (ROOT/"confirmation").exists() and not (ROOT/"confirmation-plan.json").exists(),
            "首批未通过不能生成反序采用证据")
    require((ROOT/"report.md").read_text(encoding="utf-8") == report.render([("首批", primary)]),
            "原冻结报告与重算结果不符")
    guard = protocol.read(ROOT/"public-guard.json")
    runlog = (ROOT/"public-run.log").read_text(encoding="utf-8-sig")
    require(f"已持有 {len(guard['protected'])} 个冻结可执行文件的只读共享句柄" in runlog
            and "546/546" in runlog and "Traceback " not in runlog, "主批次或程序保全没有完整结束")

    protocol.check_protected(plan)
    require(primary["summary"]["mapped_history_exact_pairs"] == 182
            and primary["summary"]["mapped_history_manifest_sha256"] == campaign.MANIFEST_178,
            "第178轮候选完整非计时复核不符")

    frozen_sources = plan["source_sha256"]
    build = protocol.read(ROOT/"build-proof.json")
    require(len(frozen_sources) == 142 and frozen_sources == build["source_sha256"]
            and all(name in frozen_sources for name in KEY_SOURCES), "142项源清单或关键源码不完整")
    for name, digest in frozen_sources.items():
        require(sha(REPO/name) == digest, "当前源码与冻结清单不符 " + name)
    require(sha(REPO/"build/release/solver.exe") == primary["candidate_sha"]
            == sha(ROOT/"solver-r179-candidate.exe"), "正常构建与隔离程序身份不符")
    entries = []
    for path in sorted(ROOT.rglob("*")):
        if not path.is_file() or path.suffix.lower() in BINARY_SUFFIXES:
            continue
        relative = path.relative_to(ROOT)
        if NAME in relative.parts or "__pycache__" in relative.parts:
            continue
        name = relative.as_posix()
        compress = name in {"plan.json", "public/runs.jsonl"}
        entries.append((path, name, compress, sha(path)))
    for name, digest in frozen_sources.items():
        entries.append((REPO/name, "source/"+name, False, digest))
    previous = protocol.read(REPO/campaign.R178/"evidence/source-manifest.json")["frozen_plan_source_sha256"]
    changed = sorted(name for name,digest in frozen_sources.items() if previous.get(name) != digest)
    expected_changes = {"src/ipm.cpp", "include/solver/detail/leaf_normal_cholesky.hpp",
                        "tests/test_ipm_kernel.cpp", "tests/test_leaf_normal.cpp"}
    require(set(changed) == expected_changes and len(frozen_sources)-len(changed) == 138,
            "相对第178轮源码变更超出四项授权范围")
    source_manifest = dict(round=179, source_count=142, key_sources=list(KEY_SOURCES),
        frozen_plan_source_sha256=frozen_sources, normal_build_source_sha256=build["source_sha256"],
        snapshots="source/", snapshots_match_both_manifests=True,
        experimental_cpp_compile_units=build["experimental_compile_units"],
        previous_source_manifest_sha256=sha(REPO/campaign.R178/"evidence/source-manifest.json"),
        unchanged_from_r178=138, changed_from_r178=changed)
    state = dict(round=179, standard_build="正常CMake生产入口", standard_executable_path=str(REPO/"build/release/solver.exe"),
        standard_executable_sha256=primary["candidate_sha"], executable_packaged=False,
        official_optional_capabilities={"small_primal_schur":dict(cli="--ipm-small-primal-schur on|off",default=False),
                                       "leaf_normal_elimination":dict(cli="--ipm-leaf-normal-elimination on|off",default=False)},
        default_performance_adopted_this_round=False, main_adoption_gate_pass=False,
        closeout_production_published=False,
        meaning="结项production_published=false指未通过并发布本轮默认性能采用，不表示正式可选C++能力不存在。",
        primary_public_processes=546, reverse_confirmation_started=False, formal_500_started=False,
        current_frozen_source_count=142, current_sources_match_standard_build=True,
        previous_round_non_time_matches=182, previous_round_time_used_for_speed_claim=False,
        extra_profile_runs_this_round=0, primary_summary_sha256=primary["hashes"]["summary"],
        build_proof_sha256=sha(ROOT/"build-proof.json"),
        known_console_label_typo="冻结report.py末尾print保留第178轮字样；计划、数据和结项实际round均为179。",
        run_observation=dict(initial_tool_output_context_truncated=True,
            original_unified_session_id=None, original_wrapper_exit_code=None,
            original_wrapper_exit_code_claimed=False,
            terminal_confirmed_by=["546/546日志和完整summary", "冻结后全部保护输入散列核对通过",
                "546条离线复算与原summary逐项一致", "报告依赖验证及报告生成exit0",
                "hold脚本末尾逐executable再次核对"],
            solver_rerun_required=False))
    checks = dict(round=179, main_replayed=True, main_plan_sha256=primary["hashes"]["plan"],
        main_raw_sha256=primary["hashes"]["raw"], main_summary_sha256=primary["hashes"]["summary"],
        mapped_history_exact_pairs=primary["summary"]["mapped_history_exact_pairs"],
        mapped_history_manifest_sha256=campaign.MANIFEST_178,
        known_console_label_typo="原冻结report.py末尾print保留第178轮字样；计划、数据、报告和结项的实际round均为179。",
        score_inputs_rewritten=False, new_solver_processes=0)
    for name, value in (("source-manifest.json", source_manifest), ("production-state.json", state),
                        ("archive-checks.json", checks)):
        data = json_bytes(value)
        entries.append((data, name, False, sha256(data).hexdigest()))
    targets = [name+(".gz" if compressed else "") for _, name, compressed, _ in entries]
    require(len(targets) == len(set(targets)), "归档目标条目重名")
    return entries


def verify(output):
    manifest = json.loads((output/"manifest.json").read_text(encoding="utf-8"))
    files = {path.relative_to(output).as_posix() for path in output.rglob("*") if path.is_file()}
    require(files == {*manifest, "manifest.json"}, "归档实件与清单不一致")
    for name, digest in manifest.items():
        path = output/name
        require(path.resolve().is_relative_to(output.resolve()) and sha(path) == digest,
                "归档散列或相对路径无效 " + name)
        require(path.suffix.lower() not in BINARY_SUFFIXES, "归档不能包含可执行或编译二进制")
    index = json.loads((output/"evidence/archive-index.json").read_text(encoding="utf-8"))
    for item in index["objects"]:
        path = output/item["stored"]
        require((logical_sha(path) if item["gzip"] else sha(path)) == item["logical_sha256"],
                "压缩原逻辑SHA或复制实件不符 " + item["stored"])
    def read(name):
        return json.loads((output/"evidence"/name).read_text(encoding="utf-8"))
    source = read("source-manifest.json")
    require(source["source_count"] == 142 and source["frozen_plan_source_sha256"] == source["normal_build_source_sha256"],
            "归档生产源码清单不符")
    for name, digest in source["frozen_plan_source_sha256"].items():
        require(sha(output/"evidence/source"/name) == digest, "源码快照损坏 " + name)
    checks, main, state = read("archive-checks.json"), read("public/summary.json"), read("production-state.json")
    require(logical_sha(output/"evidence/plan.json.gz") == checks["main_plan_sha256"] == main["plan_sha256"]
            and logical_sha(output/"evidence/public/runs.jsonl.gz") == checks["main_raw_sha256"] == main["raw_sha256"]
            and main["round"] == 179 and main["adoption_gate_pass"] is False
            and checks["mapped_history_exact_pairs"] == main["mapped_history_exact_pairs"] == 182
            and checks["mapped_history_manifest_sha256"] == main["mapped_history_manifest_sha256"]
            and state["default_performance_adopted_this_round"] is False,
            "主评分、历史轨迹或生产可选状态绑定不符")
    return len(manifest)


def archive(output, entries):
    require(not output.exists(), "归档目标已经存在")
    with TemporaryDirectory(prefix=".leaf-production-", dir=output.parent) as temporary:
        require(Path(temporary).resolve().is_relative_to(output.parent.resolve()), "临时目录超出目标父目录")
        package = Path(temporary)/NAME
        evidence = package/"evidence"
        manifest, objects = {}, []
        for source, name, compressed, expected in entries:
            stored = name+(".gz" if compressed else "")
            target = evidence/stored
            require(target.resolve().is_relative_to(evidence.resolve()), "复制目标超出归档")
            target.parent.mkdir(parents=True, exist_ok=True)
            if isinstance(source, bytes):
                target.write_bytes(source)
            else:
                with source.open("rb") as original, target.open("xb") as copied:
                    if compressed:
                        with gzip.GzipFile(filename="", mode="wb", fileobj=copied, mtime=0) as bundle:
                            copyfileobj(original, bundle)
                    else:
                        copyfileobj(original, copied)
                require(sha(source) == expected, "复制期间源实件变化 " + str(source))
            require((logical_sha(target) if compressed else sha(target)) == expected, "复制或压缩后逻辑SHA不符")
            relative = target.relative_to(package).as_posix()
            manifest[relative] = sha(target)
            objects.append(dict(logical=name, stored=relative, gzip=compressed, logical_sha256=expected))
        index = evidence/"archive-index.json"
        index.write_bytes(json_bytes(dict(schema=1, objects=objects, index_excludes_itself=True,
            gzip_mtime=0, executable_packaged=False, primary_score_inputs_unchanged=True)))
        manifest[index.relative_to(package).as_posix()] = sha(index)
        (package/"manifest.json").write_bytes(json_bytes(manifest))
        verify(package)
        require(not output.exists(), "打包期间目标已经产生")
        package.rename(output)
    return verify(output)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    group = parser.add_mutually_exclusive_group()
    group.add_argument("--check", action="store_true")
    group.add_argument("--output", type=Path)
    group.add_argument("--verify", type=Path)
    args = parser.parse_args()
    if args.verify is not None:
        print(f"归档完整性与逻辑SHA复核通过：{verify(args.verify.resolve(strict=True))}项。")
        return
    if args.output is not None:
        output = args.output.resolve()
        require(output.name == NAME and output.parent in (ROOT, (REPO/"knowledge/experiments/data").resolve(strict=True)),
                "只能新建本轮具名Temp包或由主代理发布到正式归档目录")
        require(not output.exists(), "归档目标已经存在，不允许覆盖")
    entries = collect()
    if args.output is None:
        print(f"已核对{len(entries)}项主546、182条历史轨迹复核、全部初次失败及142项源码；未生成manifest、未执行求解。")
    else:
        print(f"已一次生成并复核{archive(output, entries)}项最终归档：{output}。")


if __name__ == "__main__":
    main()
