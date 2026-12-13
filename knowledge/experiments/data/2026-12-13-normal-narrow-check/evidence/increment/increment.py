"""对两份已冻结的实际候选做配对增量对照，独立于主对照的进阶判断。"""

import argparse
from copy import deepcopy
import json
from pathlib import Path
from types import SimpleNamespace
import sys

sys.dont_write_bytecode = True
import performance as primary

HERE = Path(__file__).resolve().parent
PRIOR = HERE.parents[1] / "solver-r276-20261213"
RUNNER = HERE / "performance.py"
PARENT = HERE / "fresh-use.json"
PREVIOUS = PRIOR / "public/fresh-use.json"
REFERENCE = PRIOR / "public/fresh-use-run/replay-proof.json"
PLAN = HERE / "increment.json"
RESULTS = HERE / "increment-run"
PINS = {
    RUNNER: "e9ce3ece8b961faedecc38d58efe9f89b42bf03713e1e8f4ae979d49f8da0be6",
    PREVIOUS: "15462f2e0d1030f7ddbcd05de32fe741818ea10a8831aaf99b51e502bc0219a3",
    REFERENCE: "a7b3290b4008a2c637e34827f276ee5fc787ed5e393b0a92fdaf88078f98413d",
}
require, read, sha = primary.require, primary.read, primary.sha


def schedule(old, full, engine):
    """沿主对照的模型、重复顺序交替两份实际程序，每题第二遍交换先后。"""
    prior = {(j["entry"]["model_index"], j["entry"]["repetition"]): j
             for j in old["jobs"] if j["arm"] == "candidate"}
    require(len(prior) == 182, "上轮候选不完整")
    jobs = []
    for new in full["jobs"]:
        if new["arm"] != "candidate":
            continue
        entry = new["entry"]
        i, j = entry["model_index"], entry["repetition"]
        left, right = deepcopy(prior[i, j]), deepcopy(new)
        left["arm"] = "stock"
        expected = deepcopy(new)
        expected["arm"] = "stock"
        expected["entry"]["command"][0] = old["candidate"]
        expected["entry"]["position_in_pair"] = left["entry"]["position_in_pair"]
        require(expected == left, "两臂除程序和顺序外的参数不匹配")
        for position, task in enumerate((left, right) if (i + j) % 2 == 0 else (right, left)):
            task["entry"]["position_in_pair"] = position
            engine.p.check_command(task["entry"])
            jobs.append(task)
    require({(task["entry"]["model_index"], task["entry"]["repetition"], task["arm"]) for task in jobs}
            == {(i, j, arm) for i in range(91) for j in range(2) for arm in ("stock", "candidate")},
            "增量任务存在遗漏或重复")
    require(len(jobs) == 364 and sum(j["arm"] == "stock" for j in jobs[::2]) == 91, "增量对照未平衡")
    return jobs


def make_plan(parent_digest):
    require(parent_digest and sha(PARENT) == parent_digest, "必须绑定已冻结的本轮主对照计划")
    require(all(sha(path) == digest for path, digest in PINS.items()), "主计划、驱动或上轮凭据变化")
    full = read(PARENT)
    original, engine, comparator = primary.make_plan("fresh-use", full["matched_build_sha256"])
    require(engine.identical(full, original), "主对照计划未能重建")
    ref = read(REFERENCE)
    old = read(PREVIOUS)
    require(ref["fully_identical"] and ref["round"] == 276 and ref["plan_sha256"] == sha(PREVIOUS)
            and ref["raw_sha256"] == sha(REFERENCE.parent / "runs.jsonl"), "上轮原件或复核记录变化")
    current = deepcopy(full)
    locks = current["protected"]
    for path, digest in PINS.items():
        primary.protect(locks, path, digest)
    primary.protect(locks, PARENT, parent_digest)
    primary.protect(locks, Path(__file__).resolve())
    for name in ("", "_sha256", "_build_proof", "_build_proof_sha256"):
        current["stock" + name] = old["candidate" + name]
    for k in ("stock", "stock_build_proof"):
        primary.protect(locks, current[k], current[k + "_sha256"])
    jobs = schedule(old, full, engine)
    current.update(stage="paired_increment", role="r278_increment_only", jobs=jobs, primary_sha256=parent_digest,
                   prior_sha256=sha(PREVIOUS), trace_policy="同轮两臂逐对比较非计时输出，分别对第 276 轮计分原件核对，增量对照不决定进阶")
    engine.p.check_protected(current)
    return current, engine, comparator


def summarize(rows, plan, engine, comparator):
    validator = engine.p.load_validator(plan)
    checker = SimpleNamespace(p=engine.p,
        expected_child_environment=lambda arm: engine.expected_child_environment(primary.mapped_arm(arm)))
    index = {}
    for position, (row, job) in enumerate(zip(rows, plan["jobs"], strict=True)):
        key = primary.previous.verify_run_row(row, job, plan, position, checker, validator)
        require(key not in index, "重复任务")
        index[key] = row
    pairs = [(i, j) for i in range(91) for j in range(2)]
    require(set(index) == {(a, *p) for a in primary.ARMS for p in pairs}, "增量任务缺失")
    arms = {}
    for arm in primary.ARMS:
        group = [index[arm, *p] for p in pairs]
        failures = [dict(index=row["run_index"], cause=row["quality_failure"], status=row["status"])
                    for row in group if not row["quality_pass"]]
        arms[arm] = dict(runs=len(group), quality=len(group)-len(failures), failures=failures,
                         valid=sum(r["valid_process"] for r in group),
                         configuration_matches=sum(r["configuration_matches"] for r in group))
    reference = primary.historical_candidates(engine)
    history = {arm: [] for arm in primary.ARMS}
    changes = []
    for i, j in pairs:
        d = primary.previous.trace_differences(index["candidate", i, j], index["stock", i, j], engine, comparator)
        for arm in primary.ARMS:
            fields = primary.historical_differences(index[arm, i, j], reference[i, j], engine, comparator)
            if fields:
                history[arm].append(dict(model_index=i, repetition=j, fields=fields))
        if d:
            changes.append(dict(model_index=i, repetition=j, fields=d))
    comparisons = primary.effect_table(index, plan, arms)
    return dict(round=278, stage=primary.STAGE, processes=len(rows), arms=arms, comparisons=comparisons,
                all_quality_pass=all(row["quality_pass"] for row in rows), eligible_for_confirmation=False,
                exact_pairs=len(pairs)-len(changes), differences=changes,
                r276_exact_pairs={arm: len(pairs)-len(history[arm]) for arm in primary.ARMS},
                r276_differences=history, non_time_gate_pass=not changes and not any(history.values()),
                threads=plan["threads"], sgm_shift_seconds=plan["sgm_shift"])


def report_text(summary):
    lines = ["# 第 278 轮两候选增量对照", "",
             "各 91 题两次，逐题交换先后，均为单 CPU 单线程，5 秒求解、35 秒进程，同一质量验收与计罚。"
             "按题配对重采样，保留两次重复。该批仅评价复用窄化结果的增量，不参与四组主对照的进阶判断。", "",
             "| 两个实际参测程序 | 达标 | 端到端 SGM10 毫秒 | 求解与验算 SGM10 毫秒 |", "| --- | ---: | ---: | ---: |"]
    for arm, label in [("stock", "第 276 轮候选"), ("candidate", "第 278 轮候选")]:
        v = summary["arms"][arm]
        lines.append(f"| {label} | {v['quality']}/{v['runs']} | {1000*v['wall_sgm10_seconds']:.3f} | "
                     f"{1000*v['numerical_sgm10_seconds']:.3f} |")
    comp = summary["comparisons"]["candidate/stock"]
    lo, hi = comp["wall"]["ratio_ci95"]
    lines += ["", f"第 278 轮相对第 276 轮的端到端时间变化 {comp['wall']['percent_change']:+.3f}%，"
              f"比值 95% 区间 [{lo:.6f}, {hi:.6f}]。求解与验算变化 {comp['numerical']['percent_change']:+.3f}%。"
              f"全体有 {summary['exact_pairs']}/182 对非计时结果一致。",
              f"与第 276 轮计分原件核对，上轮候选与本轮候选分别有 {summary['r276_exact_pairs']['stock']}/182 对"
              f"和 {summary['r276_exact_pairs']['candidate']}/182 对非计时结果一致。跨轮计时不参与增量估算。"]
    return "\n".join(lines) + "\n"


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("action", choices=("freeze", "check", "run", "analyze", "verify"))
    p.add_argument("--sha")
    p.add_argument("--parent-sha", help="冻结增量计划时指定本轮四组主计划 SHA256")
    args = p.parse_args()
    parent_digest = args.parent_sha.lower() if args.parent_sha else None
    if args.action != "freeze":
        require(args.sha and sha(PLAN) == args.sha, "增量计划散列变化")
        saved = read(PLAN)["primary_sha256"]
        require(parent_digest is None or parent_digest == saved, "四组主计划与增量绑定不同")
        parent_digest = saved
    plan, engine, comparator = make_plan(parent_digest)
    primary.ARMS = ("stock", "candidate")
    primary.EFFECTS = (("candidate", "stock"),)
    primary.STAGE = "paired_increment"
    if args.action == "freeze":
        primary.save(PLAN, plan)
        print(sha(PLAN))
        return
    require(args.sha and sha(PLAN) == args.sha and engine.identical(plan, read(PLAN)), "增量计划未能重建")
    if args.action == "check":
        print("364 项配对增量任务已核对")
    elif args.action == "run":
        primary.capture(plan, engine, PLAN, RESULTS)
    else:
        primary.summarize = summarize
        primary.report_text = report_text
        primary.analyze(args.action, plan, engine, comparator, PLAN, RESULTS)


if __name__ == "__main__":
    main()
