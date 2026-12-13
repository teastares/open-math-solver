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
PRIOR = HERE.parents[1] / "solver-r275-20261213"
RUNNER = HERE / "performance.py"
PARENT = HERE / "fresh-use.json"
PREVIOUS = PRIOR / "public/fresh-use.json"
REFERENCE = PRIOR / "public/fresh-use-run/replay-proof.json"
PLAN = HERE / "increment.json"
RESULTS = HERE / "increment-run"
PINS = {
    PARENT: "15462f2e0d1030f7ddbcd05de32fe741818ea10a8831aaf99b51e502bc0219a3",
    RUNNER: "ecc92a1bc561ee48c4a2c326fd459af66a3e6f2395f943e62b5f9cac60d088dd",
    PREVIOUS: "6ca41916b5fb8029cbbca7e4276223e9a35a9600e0b215566f7d381b441041a3",
    REFERENCE: "5146f420f1388be09e723c053314ce9b9ca6e2c2b5f2ed6e248f8be294faebea",
}
require, read, sha = primary.require, primary.read, primary.sha


def make_plan():
    require(all(sha(path) == digest for path, digest in PINS.items()), "主计划、驱动或上轮凭据变化")
    full = read(PARENT)
    original, engine, comparator = primary.make_plan("fresh-use", full["matched_build_sha256"])
    require(engine.identical(full, original), "主对照计划未能重建")
    ref = read(REFERENCE)
    old = read(PREVIOUS)
    require(ref["fully_identical"] and ref["round"] == 275 and ref["plan_sha256"] == sha(PREVIOUS)
            and ref["raw_sha256"] == sha(REFERENCE.parent / "runs.jsonl"), "上轮原件或复核记录变化")
    prior = {(j["entry"]["model_index"], j["entry"]["repetition"]): j
             for j in old["jobs"] if j["arm"] == "candidate"}
    require(len(prior) == 182, "上轮候选不完整")
    primary.ARMS = ("stock", "candidate")
    primary.EFFECTS = (("candidate", "stock"),)
    primary.STAGE = "paired_increment"
    current = deepcopy(full)
    locks = current["protected"]
    for path, digest in PINS.items():
        primary.protect(locks, path, digest)
    primary.protect(locks, Path(__file__).resolve())
    for name in ("", "_sha256", "_build_proof", "_build_proof_sha256"):
        current["stock" + name] = old["candidate" + name]
    for k in ("stock", "stock_build_proof"):
        primary.protect(locks, current[k], current[k + "_sha256"])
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
        expected["entry"]["command"][0] = current["stock"]
        expected["entry"]["position_in_pair"] = left["entry"]["position_in_pair"]
        require(expected == left, "两臂除程序和顺序外的参数不匹配")
        for position, task in enumerate((left, right) if (i + j) % 2 == 0 else (right, left)):
            task["entry"]["position_in_pair"] = position
            engine.p.check_command(task["entry"])
            jobs.append(task)
    require(len(jobs) == 364 and sum(j["arm"] == "stock" for j in jobs[::2]) == 91, "增量对照未平衡")
    current.update(stage=primary.STAGE, role="r276_increment_only", jobs=jobs, primary_sha256=sha(PARENT),
                   prior_sha256=sha(PREVIOUS), trace_policy="同轮两臂非计时输出逐对比较，增量对照不决定进阶")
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
    changes = []
    for i, j in pairs:
        d = primary.previous.trace_differences(index["candidate", i, j], index["stock", i, j], engine, comparator)
        if d:
            changes.append(dict(model_index=i, repetition=j, fields=d))
    comparisons = primary.effect_table(index, plan, arms)
    return dict(round=276, stage=primary.STAGE, processes=len(rows), arms=arms, comparisons=comparisons,
                all_quality_pass=all(row["quality_pass"] for row in rows), eligible_for_confirmation=False,
                exact_pairs=len(pairs)-len(changes), differences=changes, threads=1, sgm_shift_seconds=10)


def report_text(summary):
    lines = ["# 第 276 轮两候选增量对照", "",
             "各 91 题两次，逐题交换先后，均为单 CPU 单线程，5 秒求解、35 秒进程，同一质量验收与计罚。"
             "按题配对重采样，保留两次重复。该批仅评价首验合并的增量，不参与四组主对照的进阶判断。", "",
             "| 两个实际参测程序 | 达标 | 端到端 SGM10 毫秒 | 求解与验算 SGM10 毫秒 |", "| --- | ---: | ---: | ---: |"]
    for arm, label in [("stock", "第 275 轮候选"), ("candidate", "第 276 轮候选")]:
        v = summary["arms"][arm]
        lines.append(f"| {label} | {v['quality']}/{v['runs']} | {1000*v['wall_sgm10_seconds']:.3f} | "
                     f"{1000*v['numerical_sgm10_seconds']:.3f} |")
    comp = summary["comparisons"]["candidate/stock"]
    lo, hi = comp["wall"]["ratio_ci95"]
    lines += ["", f"第 276 轮相对第 275 轮的端到端时间变化 {comp['wall']['percent_change']:+.3f}%，"
              f"比值 95% 区间 [{lo:.6f}, {hi:.6f}]。求解与验算变化 {comp['numerical']['percent_change']:+.3f}%。"
              f"全体有 {summary['exact_pairs']}/182 对非计时结果一致。"]
    return "\n".join(lines) + "\n"


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("action", choices=("freeze", "check", "run", "analyze", "verify"))
    p.add_argument("--sha")
    args = p.parse_args()
    plan, engine, comparator = make_plan()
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
