"""以第 273 轮首批的四个程序逐配对反序复验，复用冻结的计时和评分实现。"""

import argparse
from copy import deepcopy
from hashlib import file_digest
import importlib.util
from pathlib import Path
import sys

sys.dont_write_bytecode = True
HERE = Path(__file__).resolve().parent
PRIMARY = HERE / "fresh-use.json"
REPLAY = HERE / "fresh-use-run/replay-proof.json"
RUNNER = HERE / "performance.py"
EXPECTED = {
    RUNNER: "97eda830b92960a3b600004936c159417eacbb9ffc286ca844d4bb2d89ac8f48",
    PRIMARY: "c67c4c74cf39a0ae01251e6f09344ccacdb4aa5b30c8965926ccb1649241d6b9",
    REPLAY: "1c049e7ea9e9bcf5f2d8f985cb7d318212b1c9b6ad9eb2d07228b76224555601",
}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("action", choices=("freeze", "check", "run", "analyze", "verify"))
    parser.add_argument("--sha")
    args = parser.parse_args()
    for source, digest in EXPECTED.items():
        with source.open("rb") as stream:
            if file_digest(stream, "sha256").hexdigest() != digest:
                raise ValueError(f"首批绑定文件变化 {source}")
    spec = importlib.util.spec_from_file_location("primary273", RUNNER)
    base = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(base)
    earlier = base.read(PRIMARY)
    original, engine, comparator = base.make_plan("fresh-use", earlier["matched_build_sha256"])
    base.require(engine.identical(earlier, original), "首批任务无法复建")
    plan = deepcopy(original)
    locks = plan["protected"]
    for path, digest in EXPECTED.items():
        base.protect(locks, path, digest)
    base.protect(locks, Path(__file__).resolve())
    proof = base.read(REPLAY)
    base.require(proof["fully_identical"] and proof["plan_sha256"] == EXPECTED[PRIMARY]
                 and proof["round"] == 273, "首批未独立复算")
    for name, key in (("runs.jsonl", "raw"), ("summary.json", "summary"), ("run-proof.json", "run_proof"),
                      ("analysis-proof.json", "analysis_proof"), ("report.md", "report")):
        base.protect(locks, REPLAY.parent / name, proof[key + "_sha256"])
    first = base.read(REPLAY.parent / "summary.json")
    captured = base.read(REPLAY.parent / "run-proof.json")
    base.require(first["stage"] == captured["stage"] == original["stage"] == "full_lp_primary"
                 and captured["raw_sha256"] == first["raw_sha256"] == proof["raw_sha256"]
                 and captured["plan_sha256"] == first["plan_sha256"] == proof["plan_sha256"],
                 "采集、汇总与独立复算摘要不一致")
    base.require(first["all_quality_pass"] and first["eligible_for_confirmation"]
                 and first["stock_official_exact_pairs"] == 182, "不满足冻结的反序条件")
    base.STAGE = "full_lp_confirmation"
    plan.update(stage=base.STAGE, reverse_confirmation=True, primary_plan_sha256=EXPECTED[PRIMARY],
                primary_raw_sha256=proof["raw_sha256"], role="r273_fixed_public_confirmation")
    jobs = plan["jobs"]
    for index in range(0, len(jobs), 4):
        jobs[index:index + 4] = reversed(jobs[index:index + 4])
        for i in range(4):
            job = jobs[index + i]
            job["entry"]["position_in_pair"] = i
            unchanged = deepcopy(original["jobs"][index + 3 - i])
            base.require(unchanged["entry"]["position_in_pair"] == 3 - i, "原组内位置不完整")
            unchanged["entry"]["position_in_pair"] = i
            base.require(unchanged == job, "反序时改动了任务")
            engine.p.check_command(job["entry"])
    engine.p.check_protected(plan)
    path, output = HERE / "confirmation.json", HERE / "confirmation-run"
    if args.action == "freeze":
        base.save(path, plan)
        print(base.sha(path))
        return
    base.require(args.sha and args.sha == base.sha(path) and engine.identical(plan, base.read(path)),
                 "反序任务无法复建")
    if args.action == "check":
        print(f"已核对 {len(jobs)} 个反序任务。")
    elif args.action == "run":
        base.capture(plan, engine, path, output)
    else:
        base.analyze(args.action, plan, engine, comparator, path, output)


if __name__ == "__main__":
    main()
