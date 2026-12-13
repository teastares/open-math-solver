"""核对固定公开 LP 的正式 C++ 和 HiGHS，按各阶段时钟分摊端到端 SGM10 差值。

从仓库根目录运行。默认复算第 269 轮、第 273 轮两批。
可重复追加 --append 某批的runs.jsonl 该批replay-proof.json的SHA256。
只读原有计时和独立复算凭据，不重跑求解器。若任一正式或对照运行失败则停止，
不能把失败惩罚或缺失时钟作为实际阶段耗时分解。
"""

import argparse
from hashlib import sha256
import json
import math
from pathlib import Path


HISTORY = (
    ("269-20261205", "fresh-use", "d230acfec3ad94eb9b109ade83ff9af368cbc058c30576647447342f904d153d"),
    ("273-20261213", "fresh-use", "1c049e7ea9e9bcf5f2d8f985cb7d318212b1c9b6ad9eb2d07228b76224555601"),
    ("273-20261213", "confirmation", "5a805ad127f873b6ddddb215aa1f843de7a75370ba826423ef51e5b98a6ef1f0"),
)
ARMS = ("baseline", "highs")
PROTOCOL = dict(model_count=91, repeats=2, threads=1, seed=0, wall_timeout=35, time_limit=5, sgm_shift=10,
                current_host_identity_sha256="334e4526cf693e267819699086adc305928063e77e38909d7ef3932552eb88ae",
                baseline_sha256="0f855fea5515161f119d48dcbfbe32cb656a20b5548a2f6ecfac33643a51de06",
                highs_sha256="76ea3fc02f9d6f4e5c17d3e5c625594553eea42b7d585eefae091723e067126c")
KEYS = [(i, j) for i in range(91) for j in range(2)]
STAGES = ("read", "solve", "verify", "internal_other", "external_other")
BUCKETS = ("under_1024", "1024_to_32767", "32768_or_more")


def check(condition, reason):
    if not condition:
        raise ValueError(reason)


def digest(data):
    return sha256(data).hexdigest()


def identity(value):
    return digest(json.dumps(value, sort_keys=True, separators=(",", ":"), allow_nan=False).encode())


def verified(path, expected):
    data = path.read_bytes()
    check(digest(data) == expected, f"散列不符 {path}")
    return data


def shifted(values):
    return 10 * math.expm1(math.fsum(math.log1p(v / 10) for v in values) / len(values))


def metrics(row, entry, plan):
    report, arm = row["report"], row["arm"]
    check(row["valid_process"] is True and row["configuration_matches"] is True
          and row["status"] == "optimal" and row["quality_pass"] is True
          and not row["numerical_budget_exceeded"] and not row["wall_budget_exceeded"],
          "正式或对照未达标，停止归因并保留失败")
    check(row["solver_sha256_before"] == row["solver_sha256_after"] == plan[arm + "_sha256"]
          and report["options"] == entry["expected_options"] and report["backend"] == entry["backend"]
          and report["backend_version"] == entry["backend_version"] and row["seed"] == plan["seed"],
          "实际程序、后端或选项不符")
    env = row["actual_child_environment"]
    check(all(env[k] == "1" for k in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS")),
          "实际线程配置不符")
    wall = row["elapsed_wall_seconds"]
    times = report["timings"]
    read, solve, verify, total = [times[k + "_seconds"] for k in ("read", "solve", "verification", "total")]
    numeric = row["numerical_seconds"]
    check(all(math.isfinite(t) and t >= 0 for t in (read, solve, verify, total, wall))
          and math.isclose(numeric, solve + verify, abs_tol=1e-12)
          and wall == row["quality_penalized_wall_seconds"] and numeric == row["quality_penalized_numerical_seconds"]
          and wall >= total >= read + solve + verify - 1e-12, "时钟、惩罚或阶段关系异常")
    # 内部、外部余数仅指两个时钟差，不推断具体的进程启动、调度或缓存原因。
    clocks = dict(zip(STAGES, (read, solve, verify, total - math.fsum((read, solve, verify)), wall - total), strict=True))
    non_time = identity([row["input"], row["model_sha256"], row["command"], env, row["seed"],
                         {k: v for k, v in report.items() if k != "timings"}])
    proxy = (report["ipm_factor_nonzeros"] or 0) * (report["ipm_factorizations"] or 0)
    return dict(wall=wall, numeric=numeric, clocks=clocks, non_time=non_time,
                nnz=report["model"]["nonzeros"], proxy=proxy, model=(row["input"], row["model_sha256"]))


def load(raw, pin):
    root = raw.parent
    replay = json.loads(verified(root / "replay-proof.json", pin))
    check(replay["fully_identical"] is True, "未独立复算")
    plan_path = root.parent / (root.name.removesuffix("-run") + ".json")
    plan = json.loads(verified(plan_path, replay["plan_sha256"]))
    run = json.loads(verified(root / "run-proof.json", replay["run_proof_sha256"]))
    analysis = json.loads(verified(root / "analysis-proof.json", replay["analysis_proof_sha256"]))
    summary = json.loads(verified(root / "summary.json", replay["summary_sha256"]))
    verified(root / "report.md", replay["report_sha256"])
    check(all(plan[k] == v for k, v in PROTOCOL.items()) and not plan["preflight_only"]
          and plan["stage"] in ("full_lp_primary", "full_lp_confirmation")
          and plan["stage"] == run["stage"] == summary["stage"]
          and len(plan["jobs"]) == run["processes"] == summary["processes"] == 728
          and all(run["image_sha256"][a] == plan[a + "_sha256"] for a in ARMS), "程序或协议变化")
    check(plan["round"] == replay["round"] and all(x[k] == replay[k] for x in (run, analysis, summary)
          for k in ("round", "plan_sha256", "raw_sha256"))
          and replay["run_token"] == analysis["run_token"] == run["process_token"]
          and len({x["process_token"] for x in (run, analysis, replay)}) == 3
          and all(analysis[k] == replay[k] for k in ("summary_sha256", "run_proof_sha256")),
          "采集、分析、独立复算凭据不一致")
    records, seen = {a: {} for a in ARMS}, set()
    lines = verified(raw, replay["raw_sha256"]).splitlines()
    for idx, (line, job) in enumerate(zip(lines, plan["jobs"], strict=True)):
        row, entry = json.loads(line), job["entry"]
        arm = row["arm"]
        key = row["model_index"], row["repetition"]
        check(idx == row["run_index"] and arm == job["arm"] and (arm, key) not in seen
              and key == (entry["model_index"], entry["repetition"])
              and row["command"] == entry["command"] and row["input"] == entry["input"]
              and row["model_sha256"] == row["model_sha256_after"] == entry["sha256"], "运行身份或顺序变化")
        seen.add((arm, key))
        if arm in ARMS:
            records[arm][key] = metrics(row, entry, plan)
    check(seen == {(arm, k) for arm in (*ARMS, "stock", "candidate") for k in KEYS}, "四组分母或配对错误")
    for arm, group in records.items():
        target = summary["arms"][arm]
        check(target["runs"] == target["quality"] == len(KEYS)
              and all(math.isclose(shifted([r[field] for r in group.values()]), target[metric + "_sgm10_seconds"],
                                   rel_tol=1e-10, abs_tol=1e-12)
                      for field, metric in (("wall", "wall"), ("numeric", "numerical"))), "SGM10 与原报告不符")
    check(all(records["baseline"][k]["model"] == records["highs"][k]["model"]
              and records["baseline"][k]["nnz"] == records["highs"][k]["nnz"] for k in KEYS), "原模型配对不同")
    receipt = dict(round=plan["round"], stage=plan["stage"], replay_sha256=pin, raw_sha256=replay["raw_sha256"],
                   plan_sha256=replay["plan_sha256"], validation_sha256=identity(plan["validation_protocol"]),
                   non_timing_sha256={a: identity([records[a][k]["non_time"] for k in KEYS]) for a in ARMS})
    return records, receipt


def slope(x, y):
    # log(10+t) 的割线斜率，重合时取导数。log1p 避免接近相等时相消。
    return math.log1p((x - y) / (10 + y)) / (x - y) if x != y else 1 / (10 + y)


def allocate(a, b):
    # 逐对按割线分摊对数差，再把全样本对数差转换成 SGM10 毫秒差。
    # 这样不同阶段、不同规模的贡献都可以相加。各档单独计算的 SGM10 不具有此性质。
    left, right = [shifted([row["wall"] for row in group.values()]) for group in (a, b)]
    rows = {}
    for k in KEYS:
        weight = 1000 * slope(a[k]["wall"], b[k]["wall"]) / (len(KEYS) * slope(left, right))
        rows[k] = {s: weight * (a[k]["clocks"][s] - b[k]["clocks"][s]) for s in STAGES}
    by_stage = {s: math.fsum(v[s] for v in rows.values()) for s in STAGES}
    gap = 1000 * (left - right)
    check(math.isclose(math.fsum(by_stage.values()), gap, abs_tol=1e-10), "阶段贡献未闭合")
    return gap, by_stage, rows


def required(a, target, stages):
    def calc(f):
        return shifted([v["wall"] - f * math.fsum(v["clocks"][s] for s in stages) for v in a.values()])

    free = calc(1)
    limit = None
    if free <= target:
        lo, hi = 0.0, 1.0
        for _ in range(55):
            mid = (lo + hi) / 2
            if calc(mid) > target:
                lo = mid
            else:
                hi = mid
        limit = 100 * hi if calc(0) > target else 0
    return dict(if_free_ms=1000 * free, minimum_uniform_reduction_percent=limit)


def percent(x, y):
    return 100 * x / y if y else None


def compare(records, receipt, ref, first):
    a, b = (records[arm] for arm in ARMS)
    check(all(records[arm][k]["non_time"] == ref[arm][k]["non_time"] for arm in ARMS for k in KEYS),
          "与第 269 轮的输入、命令、环境、种子或非计时报告不同，暂停归因")
    goal = shifted([v["wall"] for v in b.values()])
    gap, stages, rows = allocate(a, b)
    own_change, own_stages, own_rows = allocate(a, ref["baseline"])
    rival_change, rival_stages, _ = allocate(b, ref["highs"])
    buckets = {}
    for idx, name in enumerate(BUCKETS):
        keys = [k for k in KEYS if int(a[k]["nnz"] >= 1024) + int(a[k]["nnz"] >= 32768) == idx]
        buckets[name] = dict(runs=len(keys), gap_ms=math.fsum(x for k in keys for x in rows[k].values()),
                             baseline_solve_slower_than_r269=sum(a[k]["clocks"]["solve"] >
                                                                  ref["baseline"][k]["clocks"]["solve"] for k in keys))
    check(math.isclose(math.fsum(v["gap_ms"] for v in buckets.values()), gap, abs_tol=1e-10), "分档贡献未闭合")
    proxy = {}
    for cutoff in (10**6, 10**7):
        keys = [k for k in KEYS if a[k]["proxy"] >= cutoff]
        proxy[f"at_least_{cutoff}"] = dict(
            runs=len(keys), baseline_unshifted_solve_percent=percent(
                math.fsum(a[k]["clocks"]["solve"] for k in keys), math.fsum(a[k]["clocks"]["solve"] for k in KEYS)),
            baseline_solve_change_from_r269_ms=math.fsum(own_rows[k]["solve"] for k in keys))
    change = None
    if first:
        delta = gap - first["gap_ms"]
        check(math.isclose(delta, own_change - rival_change, abs_tol=1e-10), "差距变化无法复算")
        change = dict(gap_delta_ms=delta, baseline_delta_ms=own_change, highs_delta_ms=rival_change,
                      baseline_stage_delta_ms=own_stages, highs_stage_delta_ms=rival_stages,
                      solve_share_percent=percent(stages["solve"] - first["stage_gap_ms"]["solve"], delta),
                      large_share_percent=percent(buckets[BUCKETS[-1]]["gap_ms"] -
                                                  first["nnz"][BUCKETS[-1]]["gap_ms"], delta))
    return dict(evidence=receipt, matched_non_timing_runs_per_arm=len(KEYS),
                baseline_ms=1000 * goal + gap, highs_ms=1000 * goal,
                gap_ms=gap, gap_percent=percent(gap, 1000 * goal), stage_gap_ms=stages, nnz=buckets,
                change_from_r269=change, factor_work_proxy=proxy,
                counterfactual={"+".join(s): required(a, goal, s) for s in (("solve",), ("verify",), ("solve", "verify"))})


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--tools", type=Path, default=Path(".tools"), help="历史计时目录")
    parser.add_argument("--append", nargs=2, action="append", default=[], metavar=("RAW", "REPLAY_SHA256"))
    parser.add_argument("--output", type=Path, help="输出 JSON 文件，不覆盖已有文件。省略时打印到终端")
    args = parser.parse_args()
    batches = [(args.tools / ("solver-r" + folder) / "public" / (stage + "-run") / "runs.jsonl", pin)
               for folder, stage, pin in HISTORY] + [(Path(path), pin.lower()) for path, pin in args.append]
    results = []
    for path, pin in batches:
        records, receipt = load(path, pin)
        if not results:
            reference = records
        else:
            check(receipt["validation_sha256"] == results[0]["evidence"]["validation_sha256"]
                  and all(receipt["raw_sha256"] != v["evidence"]["raw_sha256"] for v in results),
                  "质量协议变化或原件重复")
        results.append(compare(records, receipt, reference, results[0] if results else None))
    output = dict(protocol=PROTOCOL, batches=results, notes=[
        "每批 182 对正式 C++ 与 HiGHS。所有差值以正式版减 HiGHS 计算，负值表示正式版更快。",
        "阶段和规模贡献用移位对数割线换算为可加的 SGM10 毫秒。变化比例以第 269 轮为参照，分母为零时留空。",
        "大档为原输入非零元数至少 32768。规模与阶段是不同分解，解释比例不能叠加。",
        "代理为 ipm_factor_nonzeros 乘 ipm_factorizations。事后分档仅描述负载分布，不代表实测访存量或浮点操作数。",
        "反事实只成比例缩短指定时钟，其余全部保持不变。即使无成本也追不上时，所需比例留空。"])
    text = json.dumps(output, ensure_ascii=False, allow_nan=False, indent=2)
    if args.output:
        with args.output.open("x", encoding="utf-8", newline="\n") as stream:
            print(text, file=stream)
    else:
        print(text)


if __name__ == "__main__":
    main()
