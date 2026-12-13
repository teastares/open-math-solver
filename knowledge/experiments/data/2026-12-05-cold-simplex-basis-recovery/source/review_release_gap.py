"""从已独立复算的第 269 轮原件重算正式版差距与耗时分布。"""

import argparse
from collections import Counter
from hashlib import file_digest
import json
import math
from pathlib import Path

ARMS = ("baseline", "highs")
STAGES = ("read", "solve", "verify", "other")


def shifted(times):
    return 10 * math.expm1(math.fsum(math.log1p(t / 10) for t in times) / len(times))


def read_rows(path):
    paired = {}
    with path.open(encoding="utf-8") as stream:
        for line in stream:
            run = json.loads(line)
            arm = run["arm"]
            if arm not in ARMS:
                continue
            if not run["quality_pass"] or run["quality_penalized_wall_seconds"] != run["elapsed_wall_seconds"]:
                raise ValueError("第 269 轮正式/HiGHS 应全部按真实经过时间达标")
            key = arm, run["model_index"], run["repetition"]
            if key in paired:
                raise ValueError("正式/HiGHS 有重复记录")
            report = run["report"]
            clocks = report["timings"]
            pid = report["model"]["nonzeros"]
            t = run["elapsed_wall_seconds"]
            numeric = {stage: clocks[name] for stage, name in zip(
                STAGES[:3], ("read_seconds", "solve_seconds", "verification_seconds"), strict=True)}
            numeric["other"] = t - math.fsum(numeric.values())
            if numeric["other"] < 0:
                raise ValueError("子进程墙钟必须覆盖各阶段耗时")
            paired[key] = (t, numeric, pid, run["input"], run["model_sha256"])
    if set(paired) != {(arm, i, j) for arm in ARMS for i in range(91) for j in range(2)}:
        raise ValueError("各组模型索引或重复数不完整")
    return paired


def stage_attribution(paired):
    stage_logs, bucket_logs, bucket_cases = Counter(), Counter(), Counter()
    for i in range(91):
        for j in range(2):
            ours, original, nnz, path, digest = paired["baseline", i, j]
            highs, comparator, h_nnz, h_path, h_digest = paired["highs", i, j]
            if (nnz, path, digest) != (h_nnz, h_path, h_digest):
                raise ValueError("配对模型身份不一致")
            log_delta = math.log1p(ours / 10) - math.log1p(highs / 10)
            weight = log_delta / (ours - highs) if ours != highs else 1 / (10 + ours)
            for stage in STAGES:
                stage_logs[stage] += weight * (original[stage] - comparator[stage])
            bucket = "under_1024" if nnz < 1024 else "1024_to_32767" if nnz < 32768 else "32768_or_more"
            bucket_logs[bucket] += log_delta
            bucket_cases[bucket] += 1
    whole = math.fsum(bucket_logs.values())
    if not math.isclose(whole, math.fsum(stage_logs.values()), rel_tol=1e-10, abs_tol=1e-15):
        raise ValueError("端到端差值无法归入已知阶段")
    return ({stage: 100 * stage_logs[stage] / whole for stage in STAGES},
            {bucket: {"runs": bucket_cases[bucket], "net_log_gap_percent": 100 * value / whole}
             for bucket, value in bucket_logs.items()})


def cost_reduction(baseline, goal, stages):
    def recalc(fraction):
        return shifted([t - fraction * math.fsum(clocks[stage] for stage in stages)
                        for t, clocks in baseline])
    free = recalc(1)
    if free > goal:
        return {"sgm10_if_free_ms": 1000 * free, "minimum_uniform_reduction_percent": None}
    lo, hi = 0.0, 1.0
    for _ in range(55):
        mid = (lo + hi) / 2
        if recalc(mid) > goal:
            lo = mid
        else:
            hi = mid
    return {"sgm10_if_free_ms": 1000 * free, "minimum_uniform_reduction_percent": 100 * hi}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    for arg in ("raw", "replay", "output"):
        parser.add_argument(arg, type=Path)
    args = parser.parse_args()
    replay = json.loads(args.replay.read_text(encoding="utf-8"))
    with args.raw.open("rb") as stream:
        expected = file_digest(stream, "sha256").hexdigest()
    if replay.get("round") != 269 or replay.get("fully_identical") is not True or replay["raw_sha256"] != expected:
        raise ValueError("原始结果与第 269 轮复算凭据不一致")
    paired = read_rows(args.raw)
    scores = {arm: shifted([record[0] for key, record in paired.items() if key[0] == arm]) for arm in ARMS}
    timing, bins = stage_attribution(paired)
    baseline = [(record[0], record[1]) for key, record in paired.items() if key[0] == "baseline"]
    result = {
        "round": 272, "formal_source_round": 269, "raw_sha256": expected, "pairs": 182,
        "sgm10_ms": {key: 1000 * score for key, score in scores.items()},
        "formal_wall_gap_percent": 100 * (scores["baseline"] / scores["highs"] - 1),
        "stage_net_shifted_log_gap_percent": timing, "input_nnz_bucket": bins,
        "counterfactual": {"+".join(keys): cost_reduction(baseline, scores["highs"], keys)
                           for keys in (("read",), ("solve",), ("verify",), ("solve", "verify"), ("other",))},
    }
    with args.output.open("x", encoding="utf-8", newline="\n") as stream:
        json.dump(result, stream, ensure_ascii=False, indent=2, allow_nan=False)
        stream.write("\n")


if __name__ == "__main__":
    main()
