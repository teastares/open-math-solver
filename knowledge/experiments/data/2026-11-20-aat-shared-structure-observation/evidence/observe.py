"""冻结91个原模型的只符号观察；不执行LP优化、质量评分或速度采用门。"""
import argparse
from collections import Counter
from copy import deepcopy
import gzip
import hashlib
import json
import math
import os
from pathlib import Path
import subprocess
import sys
import time

sys.dont_write_bytecode = True
import validation

ROOT = Path(__file__).resolve().parent
REPO = Path("E:/Documents/codes/solver")
PARENT = REPO/"knowledge/experiments/data/2026-11-20-aat-scatter-cache"
PARENT_SHA = "617df67a79d4c0860d2d837cf4fddc96cb70cd732af1a6310027fb20af95a7de"
BASELINE = ROOT/"solver-r179-baseline.exe"
BASELINE_SHA = "4531faec9d29536b03a4651c580de12dae6ce1dc32c1040f3871dcdb6f9bb863"
PURPOSE = "实际Normal C/F/L的(j,s)共享后缀规模观察；不启用数值缓存"
require = validation.require


def sha(path):
    with Path(path).open("rb") as stream:
        return hashlib.file_digest(stream, "sha256").hexdigest()


def strict_json(value):
    def pairs(items):
        result = {}
        for key, item in items:
            require(key not in result, "重复JSON键 " + key)
            result[key] = item
        return result
    def constant(item):
        raise ValueError("非有限JSON常量 " + item)
    return json.loads(value, object_pairs_hook=pairs, parse_constant=constant)


def read(path):
    path = Path(path)
    with (gzip.open(path, "rt", encoding="utf-8") if path.suffix == ".gz" else
          path.open("r", encoding="utf-8")) as stream:
        return strict_json(stream.read())


def write(path, value):
    with Path(path).open("x", encoding="utf-8") as stream:
        json.dump(value, stream, ensure_ascii=False, indent=2, allow_nan=False)
        stream.write("\n")


def logical_sha(path):
    with (gzip.open(path, "rb") if Path(path).suffix == ".gz" else Path(path).open("rb")) as stream:
        return hashlib.file_digest(stream, "sha256").hexdigest()


def parent_inputs():
    manifest = PARENT/"manifest.json"
    require(sha(manifest) == PARENT_SHA, "第180轮完整归档清单身份不符")
    objects = read(manifest)
    protected = {str(manifest.resolve()): PARENT_SHA}
    require(isinstance(objects, dict) and len(objects) == 238, "第180轮物理原件清单不全")
    for relative, digest in objects.items():
        path = (PARENT/relative).resolve(strict=True)
        require(path.is_relative_to(PARENT.resolve()) and sha(path) == digest, "第180轮归档原件损坏 " + relative)
        protected[str(path)] = digest
    index = read(PARENT/"evidence/archive-index.json")
    for item in index["objects"]:
        path = PARENT/item["stored"]
        require(path.is_relative_to(PARENT) and item["stored"] in objects and
                logical_sha(path) == item["logical_sha256"], "第180轮逻辑原件损坏 " + item["logical"])
    old_plan = read(PARENT/"evidence/plan.json.gz")
    summary = read(PARENT/"evidence/public/summary.json")
    require(old_plan["round"] == summary["round"] == 180 and len(old_plan["jobs"]) == 546 and
            summary["processes"] == 546 and summary["plan_sha256"] == logical_sha(PARENT/"evidence/plan.json.gz") and
            summary["raw_sha256"] == logical_sha(PARENT/"evidence/public/runs.jsonl.gz"), "第180轮首批原件关联不符")
    entries = {job["entry"]["model_index"]: job["entry"] for job in old_plan["jobs"]
               if job["arm"] == "baseline" and job["entry"]["repetition"] == 0}
    selected, count = {}, 0
    with gzip.open(PARENT/"evidence/public/runs.jsonl.gz", "rt", encoding="utf-8") as stream:
        for line in stream:
            row = strict_json(line)
            count += 1
            if row["arm"] != "baseline" or row["repetition"] != 0:
                continue
            i = row["model_index"]
            require(i not in selected and i in entries, "原模型重复或缺失")
            entry, report = entries[i], row["report"]
            require(row["valid_process"] and row["quality_pass"] and
                    row["solver_sha256_before"] == row["solver_sha256_after"] == BASELINE_SHA and
                    row["model_sha256"] == row["model_sha256_after"] == entry["sha256"] and
                    row["command"] == entry["command"] and validation.same(report["options"], entry["expected_options"]),
                    "历史正常基线身份、原命令或已有验收不完整")
            p = row["presolve_marker"]
            selected[i] = dict(entry=deepcopy(entry), history_report={key:deepcopy(report[key]) for key in
                (*validation.PATTERN_FIELDS, "ipm_factor_nonzeros", "backend_version", "model")},
                history_presolve={key:deepcopy(p[key]) for key in
                    ("route", "original", "reduced", "pass_model", "presolve")})
            selected[i]["history_presolve"]["native"] = {key:deepcopy(p["native"][key]) for key in ("presolve_status", "options")}
    require(count == 546 and set(selected) == set(entries) == set(range(91)), "原固定91模型不全")
    restoration = read(PARENT/"evidence/restoration-proof.json")
    before = read(ROOT/"before.json")
    require(restoration["passed"] is True and restoration["standard_executable_sha256"] == BASELINE_SHA and
            restoration["source_sha256"] == before["parent_source_sha256"] and len(restoration["source_sha256"]) == 142 and
            before["parent_executable_sha256"] == BASELINE_SHA and before["parent_manifest_sha256"] == PARENT_SHA,
            "恢复生产142源/4531起点不符")
    return selected, protected


def expected_jobs(history, observer):
    jobs = []
    for i, record in sorted(history.items()):
        entry = record["entry"]
        command = entry["command"]
        require(command[1] == "solve" and command[2] == entry["input"], "历史调用入口不符")
        options = entry["expected_options"]
        require(options["time_limit"] == 5 and options["threads"] == 1 and options["seed"] == 0 and
                options["ipm"]["small_primal_schur"] is False and options["ipm"]["leaf_normal_elimination"] is False and
                options["ipm"]["diagnostics"] is True and options["ipm"]["profile"] is False, "原预处理/资源选项改变")
        jobs.append(dict(model_index=i, input=entry["input"], sha256=entry["sha256"],
                         command=[str(observer), "inspect", *command[2:]],
                         expected_options=deepcopy(options), history_report=record["history_report"],
                         history_presolve=record["history_presolve"]))
    return jobs


def check_protected(plan):
    for path, digest in plan["protected"].items():
        require(sha(path) == digest, "冻结输入改变 " + path)


def build_plan(observer, extra, history, protected, preflight):
    observer = observer.resolve(strict=True)
    proof_path = ROOT/"build-proof.json"
    proof = read(proof_path)
    require(proof["passed"] is True, "完整构建证明未通过")
    sources = proof["source_sha256"]
    before = read(ROOT/"before.json")
    require(set(before["parent_source_sha256"]) <= set(sources), "新源清单丢失旧生产入口")
    standard = (REPO/"build/release/solver.exe").resolve(strict=True)
    require(proof["standard_sha256"] == sha(standard) and proof["observer_sha256"] == sha(observer) and
            proof["baseline_sha256"] == BASELINE_SHA, "三个程序与最终正常构建证明不符")
    locks = dict(protected)
    for path in (observer, standard, BASELINE, ROOT/"before.json", ROOT/"research.json", proof_path,
                 Path(__file__), ROOT/"validation.py", ROOT/"report.py", ROOT/"hold_executables.py", *extra):
        locks[str(path.resolve(strict=True))] = sha(path)
    for relative, digest in sources.items():
        path = (REPO/relative).resolve(strict=True)
        require(path.is_relative_to(REPO.resolve()) and sha(path) == digest, "构建源码与现存生产不符 " + relative)
        locks[str(path)] = digest
    require(sha(BASELINE) == BASELINE_SHA and observer not in (standard, BASELINE.resolve()), "程序角色或原基线身份不符")
    for job in expected_jobs(history, observer):
        require(sha(job["input"]) == job["sha256"], "固定模型已变化 " + job["input"])
        locks[str(Path(job["input"]).resolve())] = job["sha256"]
    return dict(round=181, purpose=PURPOSE, diagnostic_only=True, symbolic_only=True,
                numerical_cache_enabled=False, public_lp_optimization_processes=0, adoption_gate_pass=False,
                parent_manifest_sha256=PARENT_SHA, observer=str(observer), observer_sha256=sha(observer),
                standard=str(standard), standard_sha256=sha(standard), baseline=str(BASELINE.resolve()), baseline_sha256=BASELINE_SHA,
                source_sha256=sources, time_limit=5, wall_timeout=35, threads=1, seed=0,
                model_count=91, repetitions=1, preflight_only=preflight,
                jobs=expected_jobs(history, observer), protected=locks)


def check_plan(plan, history, protected, hashes=True):
    require(plan["round"] == 181 and plan["purpose"] == PURPOSE and plan["parent_manifest_sha256"] == PARENT_SHA and
            plan["diagnostic_only"] is True and plan["symbolic_only"] is True and
            plan["numerical_cache_enabled"] is False and plan["public_lp_optimization_processes"] == 0 and
            plan["adoption_gate_pass"] is False and (plan["time_limit"], plan["wall_timeout"], plan["threads"], plan["seed"],
            plan["model_count"], plan["repetitions"]) == (5,35,1,0,91,1), "本轮只符号合同不符")
    require(validation.same(plan["jobs"], expected_jobs(history, plan["observer"])) and
            all(plan["protected"].get(path) == digest for path,digest in protected.items()), "固定输入/命令/历史原件没有保护")
    require(plan["baseline_sha256"] == BASELINE_SHA and plan["protected"].get(plan["baseline"]) == BASELINE_SHA and
            plan["protected"].get(plan["observer"]) == plan["observer_sha256"] and
            plan["protected"].get(plan["standard"]) == plan["standard_sha256"], "三个程序的保护身份不符")
    proof = read(ROOT/"build-proof.json")
    require(proof["passed"] is True and plan["source_sha256"] == proof["source_sha256"] and
            proof["standard_sha256"] == plan["standard_sha256"] and
            proof["observer_sha256"] == plan["observer_sha256"] and proof["baseline_sha256"] == plan["baseline_sha256"] and
            all(plan["protected"].get(str((REPO/name).resolve())) == digest for name,digest in plan["source_sha256"].items()),
            "正常构建源码未完整冻结")
    if hashes:
        check_protected(plan)


def digest(path):
    try:
        return sha(path), None
    except OSError as error:
        return None, str(error)


def execute(job, plan):
    before, e1 = digest(plan["observer"])
    model_before, e2 = digest(job["input"])
    row = dict(schema_version=1, run_index=job["model_index"], model_index=job["model_index"], input=job["input"],
               command=job["command"], returncode=None, stdout="", stderr="", error=None, observation=None,
               solver_sha256_before=before, model_sha256_before=model_before)
    threads = ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS")
    environment = {k:v for k,v in os.environ.items() if not k.upper().startswith(("SOLVER_V", "SOLVER_R")) and
                   k.upper() not in {"OPENBLAS_CORETYPE", *threads}}
    environment.update(dict.fromkeys(threads, "1"))
    begin = time.perf_counter()
    try:
        result = subprocess.run(job["command"], capture_output=True, timeout=plan["wall_timeout"], env=environment)
        row.update(returncode=result.returncode, stdout=result.stdout.decode("utf-8", errors="replace"),
                   stderr=result.stderr.decode("utf-8", errors="replace"))
        try:
            row["observation"] = strict_json(result.stdout.decode("utf-8", errors="strict"))
        except (ValueError, UnicodeError) as error:
            row["error"] = str(error)
    except subprocess.TimeoutExpired as error:
        row.update(error="超过原35秒进程预算，已终止", stdout=(error.stdout or b"").decode("utf-8", errors="replace"),
                   stderr=(error.stderr or b"").decode("utf-8", errors="replace"))
    except OSError as error:
        row["error"] = str(error)
    row["elapsed_wall_seconds"] = time.perf_counter() - begin
    row["solver_sha256_after"], e3 = digest(plan["observer"])
    row["model_sha256_after"], e4 = digest(job["input"])
    row["hash_error"] = e1 or e2 or e3 or e4
    row["validation_error"] = validation.inspect(row, job, plan)
    return row


def summarize(plan, plan_path, raw):
    with (gzip.open(raw, "rt", encoding="utf-8") if Path(raw).suffix == ".gz" else Path(raw).open("r", encoding="utf-8")) as stream:
        rows = [strict_json(line) for line in stream]
    require(len(rows) == len(plan["jobs"]) == 91, "固定91次观察不完整")
    issues, models = [], []
    for row, job in zip(rows, plan["jobs"], strict=True):
        parsed = None
        try:
            parsed = strict_json(row["stdout"])
            require(validation.same(parsed, row["observation"]), "原stdout不能重放已存观察")
        except (ValueError, TypeError) as error:
            if row["observation"] is not None:
                raise ValueError("原始JSON与派生观察不一致") from error
        error = validation.inspect(row, job, plan)
        require(error == row["validation_error"], "独立观察校验不能重放")
        value = row["observation"] or {}
        complete = error is None and value.get("status") == "complete"
        stats = value.get("stats")
        usable = complete and isinstance(stats, dict) and stats.get("status") == "valid"
        if not complete:
            issues.append(dict(model_index=job["model_index"], input=job["input"], error=error or value.get("status")))
        models.append(dict(model_index=job["model_index"], input=job["input"], validation_error=error,
                           status=value.get("status"), complete=complete, stats_available=value.get("stats_available"),
                           stats_usable=usable, stats=stats, backend=(value.get("report") or {}).get("ipm_factor_backend"),
                           timings=value.get("timings"), elapsed_wall_seconds=row["elapsed_wall_seconds"]))
    usable = [m["stats"] for m in models if m["stats_usable"]]
    totals = {key:sum(v[key] for v in usable) for key in validation.STAT_COUNTS}
    return dict(round=181, diagnostic_only=True, symbolic_only=True, numerical_cache_enabled=False,
                processes=91, public_lp_optimization_processes=0, adoption_gate_pass=False, speed_claim_proven=False,
                complete_observations=sum(m["complete"] for m in models), usable_statistics=len(usable),
                unavailable_statistics=sum(m["complete"] and m["stats_available"] is False for m in models),
                backend_counts=dict(Counter(m["backend"] for m in models if m["complete"])), issues=issues,
                statistic_status_counts=dict(Counter((m["stats"] or {}).get("status", "unavailable") for m in models)),
                totals=totals, contribution_ratio_u_over_t=totals["u"]/totals["t"] if totals["t"] else None,
                observation_wall_seconds=sum(m["elapsed_wall_seconds"] for m in models),
                timings_sum_seconds={key:sum(m["timings"][key] for m in models if m["timings"]) for key in validation.TIMES},
                model_metadata_binding="复用同一预处理/canonicalize/KktFactor并核历史已有模式字段；历史未保存工作数组指纹",
                cache_bytes_contract="未来明确串行构造算法的逻辑数组负载，不是已分配缓存或进程RSS",
                slot_identity_verified=False, models=models, plan_sha256=sha(plan_path), raw_sha256=logical_sha(raw))


def guard(plan):
    programs = {plan[key]:plan[key+"_sha256"] for key in ("observer", "standard", "baseline")}
    require(len(programs) == 3, "三个程序角色必须独立")
    return dict(round=181, diagnostic_only=True, protected=programs,
                jobs=[dict(entry=dict(command=[path])) for path in sorted(programs)])


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("action", choices=("preflight", "freeze", "check", "guard", "run", "analyze"))
    parser.add_argument("--observer", type=Path)
    parser.add_argument("--protect", action="append", default=[], type=Path)
    parser.add_argument("--plan", type=Path)
    parser.add_argument("--raw", type=Path)
    parser.add_argument("--output", type=Path)
    args = parser.parse_args()
    history, protected = parent_inputs()
    if args.action in ("preflight", "freeze"):
        require(args.observer is not None, "需要实际只符号工具")
        plan = build_plan(args.observer, args.protect, history, protected, args.action == "preflight")
        check_plan(plan, history, protected)
        if args.action == "freeze":
            require(args.output is not None, "需要新计划输出")
            write(args.output, plan)
        print(f"{args.action}: 91 条只符号命令，{len(plan['protected'])} 个保护输入，未执行求解", flush=True)
        return
    require(args.plan is not None, "需要冻结计划")
    plan = read(args.plan)
    check_plan(plan, history, protected)
    if args.action == "check":
        print("91 条只符号计划与全部输入核对通过", flush=True)
    elif args.action == "guard":
        write(args.output, guard(plan))
    elif args.action == "analyze":
        write(args.output, summarize(plan, args.plan, args.raw))
    else:
        require(not plan["preflight_only"], "预检计划禁止执行观察")
        args.output.mkdir(parents=True, exist_ok=False)
        raw, plan_sha = args.output/"runs.jsonl", sha(args.plan)
        with raw.open("x", encoding="utf-8") as stream:
            for i, job in enumerate(plan["jobs"]):
                row = execute(job, plan)
                stream.write(json.dumps(row, ensure_ascii=False, allow_nan=False)+"\n")
                stream.flush()
                if (i+1) % 15 == 0 or i == 90:
                    print(f"{i+1}/91", flush=True)
        check_protected(plan)
        require(sha(args.plan) == plan_sha, "观察期间计划发生变化")
        result = summarize(plan, args.plan, raw)
        write(args.output/"summary.json", result)
        print(json.dumps({k:v for k,v in result.items() if k != "models"}, ensure_ascii=False), flush=True)


if __name__ == "__main__":
    main()
