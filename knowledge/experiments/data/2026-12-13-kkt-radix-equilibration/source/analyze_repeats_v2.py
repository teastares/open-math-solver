"""检查两批反序约束并按输入重新汇总配对工作量。"""

from collections import Counter
from copy import deepcopy
from hashlib import file_digest
from importlib.util import module_from_spec, spec_from_file_location
import json
import math
from pathlib import Path
import statistics
import sys

sys.dont_write_bytecode = True
HERE = Path(__file__).resolve().parent
PRIMARY = "c67c4c74cf39a0ae01251e6f09344ccacdb4aa5b30c8965926ccb1649241d6b9"
REVERSE = "12ee8f378f0c6b77374dd4114673a2c2f7743c9249ea908269746f67713ef665"
RUNNER = "97eda830b92960a3b600004936c159417eacbb9ffc286ca844d4bb2d89ac8f48"
COUNTS = ("ipm_factorizations", "ipm_iterations", "ipm_homogeneous_direction_solves",
          "ipm_homogeneous_scaled_refinement_steps", "ipm_refinement_steps")


def check(value, reason):
    if not value:
        raise ValueError(reason)


def sha(path):
    with path.open("rb") as stream:
        return file_digest(stream, "sha256").hexdigest()


def read(path):
    return json.loads(path.read_text(encoding="utf-8"))


def batch(name, digest):
    plan_path = HERE / (name + ".json")
    folder = HERE / (name + "-run")
    check(sha(plan_path) == digest, "冻结计划已变")
    plan = read(plan_path)
    proof = read(folder / "replay-proof.json")
    check(proof["fully_identical"] and proof["plan_sha256"] == digest
          and proof["raw_sha256"] == sha(folder / "runs.jsonl")
          and proof["summary_sha256"] == sha(folder / "summary.json"), "运行原件或复算凭据不一致")
    rows = {}
    with (folder / "runs.jsonl").open(encoding="utf-8") as stream:
        for idx, (line, job) in enumerate(zip(stream, plan["jobs"], strict=True)):
            row = json.loads(line)
            key = row["arm"], row["model_index"], row["repetition"]
            check(key == (job["arm"], job["entry"]["model_index"], job["entry"]["repetition"])
                  and row["run_index"] == idx and key not in rows, "原件顺序或身份不一致")
            rows[key] = row
    check(len(rows) == 728, "原件数目错误")
    return plan, rows, proof


def shifted(values):
    return 10000 * math.expm1(math.fsum(math.log1p(v / 10) for v in values) / len(values))


def summarize(rows, arms):
    data = {}
    for arm in arms:
        group = [rows[arm, i, j] for i in range(91) for j in range(2)]
        data[arm] = dict(quality=sum(row["quality_pass"] for row in group),
                         sgm10_ms=shifted([row["quality_penalized_wall_seconds"] for row in group]))
        if arm != "highs":
            data[arm]["work"] = {name: sum(((row["report"] or {}).get(name) or 0) for row in group)
                                  for name in COUNTS}
    out = {}
    for other in ("stock", "baseline", "highs"):
        models = {}
        for i in range(91):
            def value(arm):
                return shifted([rows[arm, i, j]["quality_penalized_wall_seconds"] for j in range(2)])
            models[i] = 100 * (value("candidate") / value(other) - 1)
        out[other] = dict(faster_models=sum(t < 0 for t in models.values()),
                          median_model_percent=statistics.median(models.values()),
                          percent=100 * (data["candidate"]["sgm10_ms"] / data[other]["sgm10_ms"] - 1))
    return {"arms": data, "candidate_against": out}


def analyze_work(rows):
    totals = {label: Counter() for label in ("same_counts", "different_counts")}
    for i in range(91):
        for j in range(2):
            old, new = rows["stock", i, j], rows["candidate", i, j]
            check(old["quality_pass"] and new["quality_pass"], "工作量分析需要每项达标")
            same = all(old["report"][key] == new["report"][key] for key in COUNTS)
            group = totals["same_counts" if same else "different_counts"]
            group["pairs"] += 1
            group["candidate_faster"] += int(new["elapsed_wall_seconds"] < old["elapsed_wall_seconds"])
            group["sum_wall_delta_ms"] += 1000 * (new["elapsed_wall_seconds"] - old["elapsed_wall_seconds"])
            group["sum_numerical_delta_ms"] += 1000 * (new["numerical_seconds"] - old["numerical_seconds"])
    return totals


def compare_highs(first, second, protocol):
    # HiGHS 后端没有 IPM 私有标记。保留完整报告、原模型解和入口状态，只移除时钟。
    def view(row):
        check(row["report"]["backend"] == "highs" and all(
            value is None for name, value in row.items() if name.endswith("_marker")),
            "HiGHS 标记与后端不一致")
        fields = ("status", "returncode", "classification", "error", "stderr", "command",
                  "configuration_matches", "quality_pass", "quality_failure", "valid_process")
        report = {k: v for k, v in row["report"].items() if k != "timings"}
        return {**{k: row[k] for k in fields}, "report": report}
    return [] if protocol.typed_equal(view(first), view(second)) else ["highs_non_timing"]


def main():
    runner = HERE / "performance.py"
    check(sha(runner) == RUNNER, "评分程序变化")
    spec = spec_from_file_location("r273_compare", runner)
    base = module_from_spec(spec)
    spec.loader.exec_module(base)
    a, first, f = batch("fresh-use", PRIMARY)
    b, reverse, r = batch("confirmation", REVERSE)
    for key in a.keys() - {"role", "stage", "jobs", "protected"}:
        check(a[key] == b[key], f"批次参数变化 {key}")
    for n, job in enumerate(a["jobs"]):
        expected = deepcopy(job)
        expected["entry"]["position_in_pair"] = 3 - n % 4
        check(expected == b["jobs"][n ^ 3], "反序有偏差")
    _, engine, comparator = base.make_plan("fresh-use", a["matched_build_sha256"])
    same = Counter()
    mismatches = []
    for key, row in first.items():
        other = reverse[key]
        check(row["model_sha256"] == other["model_sha256"], "输入身份不一致")
        differences = (compare_highs(row, other, engine.p) if key[0] == "highs" else
                       base.previous.trace_differences(row, other, engine, comparator))
        if differences:
            mismatches.append(dict(key=key, fields=differences))
        else:
            same[key[0]] += 1
    result = dict(round=273, primary_raw_sha256=f["raw_sha256"], confirmation_raw_sha256=r["raw_sha256"],
                  reversed_jobs=len(first), exact_non_timing_pairs=same, differences=mismatches,
                  primary_work=analyze_work(first), confirmation_work=analyze_work(reverse),
                  primary=summarize(first, base.ARMS), confirmation=summarize(reverse, base.ARMS))
    with (HERE / "paired-confirmation-v2.json").open("x", encoding="utf-8", newline="\n") as stream:
        json.dump(result, stream, ensure_ascii=False, indent=2, allow_nan=False)
        stream.write("\n")


if __name__ == "__main__":
    main()
