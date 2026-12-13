"""复核第 272 轮的原始配对，按对照臂终止时的缺陷区分局部恢复与原 LP 结果。"""

import argparse
from collections import Counter, defaultdict
from hashlib import file_digest
import json
import math
from pathlib import Path


MODES = ("original", "refine", "refactor")
DEFECTS = ("primal_only", "dual_only", "both")
EVENTS = ("eligible", *DEFECTS, "attempted", "accepted", "rejected")
WORK = ("primal_correction_solves", "dual_correction_solves",
        "same_basis_refactorizations", "trial_failures", "resumed_then_failed")


def check(condition, reason):
    if not condition:
        raise ValueError(reason)


def digest(path):
    with path.open("rb") as stream:
        return file_digest(stream, "sha256").hexdigest()


def shifted(times):
    return 10 * math.expm1(math.fsum(math.log1p(t / 10) for t in times) / len(times))


def load(folder):
    proof = json.loads((folder / "replay-proof.json").read_text(encoding="utf-8"))
    raw = folder / "runs.jsonl"
    summary = folder / "summary.json"
    check(proof["round"] == 272 and proof["fully_identical"] is True
          and digest(raw) == proof["raw_sha256"] and digest(summary) == proof["summary_sha256"],
          "原件或复算身份不符")
    data = json.loads(summary.read_text(encoding="utf-8"))
    records = {}
    with raw.open(encoding="utf-8") as stream:
        for index, line in enumerate(stream):
            row = json.loads(line)
            key = row["model_index"], row["repetition"], row["arm"]
            check(row["run_index"] == index and key not in records, "运行顺序或主键异常")
            check(row["valid_process"] and row["cold_route"]["rebuild_recovery"]["mode"] == key[2],
                  "缺失有效诊断")
            if not row["quality_pass"]:
                check(row["quality_penalized_wall_seconds"] == 35
                      and row["quality_penalized_numerical_seconds"] == 5, "失败未全额惩罚")
            records[key] = row
    check(set(records) == {(i, j, mode) for i in range(91) for j in range(2) for mode in MODES},
          "分母必须为三组各 182 条")
    return records, data, proof


def review(row, out):
    item = row["cold_route"]["rebuild_recovery"]
    totals = Counter()
    active = []
    for phase, ledger in item["phase"].items():
        if ledger["eligible"]:
            active.append(phase)
        check(ledger["eligible"] == sum(ledger[key] for key in DEFECTS), "缺陷分解不完整")
        check(ledger["accepted"] + ledger["rejected"] <= ledger["attempted"] <= ledger["eligible"],
              "尝试账本不一致")
        totals.update(ledger)
    for name in WORK:
        totals[name] = item[name]
    mode = row["arm"]
    if mode == "original":
        check(totals["eligible"] <= 1 and totals["attempted"] == 0 and not any(item[k] for k in WORK),
              "原路径并非唯一终止点或错误执行了候选工作")
    else:
        missing = totals["eligible"] - totals["attempted"]
        interrupted = totals["attempted"] - totals["accepted"] - totals["rejected"]
        check(not (missing or interrupted) or row["status"] == "time_limit", "存在非超时的未完成尝试")
        totals["eligible_not_started"] = missing
        totals["attempted_not_finished"] = interrupted
    out["events"].update(totals)
    if totals["eligible"]:
        out["eligible_runs"] += 1
    if totals["attempted"]:
        out["attempted_runs"] += 1
    if totals["accepted"]:
        out["accepted_runs"] += 1
        if row["quality_pass"]:
            out["accepted_then_quality"] += 1
        else:
            out["accepted_but_failed_at"][(row["cold_route"].get("stats") or {}).get("stage") or row["status"]] += 1
    if not active:
        return "none"
    return "+".join(active) + "/" + "+".join(key for key in DEFECTS if totals[key])


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("folder", type=Path, help="含已独立复算原件的目录")
    parser.add_argument("output", type=Path)
    args = parser.parse_args()
    records, summary, proof = load(args.folder)
    by_arm = {mode: dict(events=Counter(), eligible_runs=0, attempted_runs=0, accepted_runs=0,
                         accepted_then_quality=0, accepted_but_failed_at=Counter()) for mode in MODES}
    original_groups = defaultdict(Counter)
    changed = []
    for i in range(91):
        for j in range(2):
            group = [records[i, j, mode] for mode in MODES]
            check(len({(row["input"], row["model_sha256"]) for row in group}) == 1, "组内输入不一致")
            names = [review(row, by_arm[row["arm"]]) for row in group]
            bucket = original_groups[names[0]]
            bucket["runs"] += 1
            for row in group:
                bucket[row["arm"] + "_quality"] += int(row["quality_pass"])
                counter = row["cold_route"]["rebuild_recovery"]["phase"]
                approved = any(phase["accepted"] for phase in counter.values())
                bucket[row["arm"] + "_accepted_runs"] += int(approved)
                if approved:
                    bucket[row["arm"] + "_then_" + row["status"]] += 1
            if len({row["quality_pass"] for row in group}) > 1:
                changed.append(dict(model_index=i, repetition=j, original_defect=names[0],
                                    passes=[row["arm"] for row in group if row["quality_pass"]],
                                    identifiers=[row["run_index"] for row in group], defects=names))
    for mode, out in by_arm.items():
        stats = summary["arms"][mode]
        check(all(stats["recovery_counts"][k] == out["events"][k] for k in (*EVENTS, *WORK)),
              "分臂事件数与复算不一致")
        rows = [row for row in records.values() if row["arm"] == mode]
        check(sum(row["quality_pass"] for row in rows) == stats["quality"], "达标计数不一致")
        for metric in ("wall", "numerical"):
            value = shifted([row[f"quality_penalized_{metric}_seconds"] for row in rows])
            check(math.isclose(value, stats[f"{metric}_sgm10_seconds"], rel_tol=1e-12), "罚时均值不一致")
        out["quality"] = stats["quality"]
        out["pass_both_repeats"] = sum(all(records[i, j, mode]["quality_pass"] for j in range(2))
                                       for i in range(91))
    result = dict(round=272, raw_sha256=proof["raw_sha256"], independently_aggregated_processes=len(records),
                  arms=by_arm, by_original_phase_and_defect=dict(original_groups), changed_quality=changed)
    with args.output.open("x", encoding="utf-8", newline="\n") as stream:
        json.dump(result, stream, indent=2, ensure_ascii=False, allow_nan=False)
        stream.write("\n")


if __name__ == "__main__":
    main()
