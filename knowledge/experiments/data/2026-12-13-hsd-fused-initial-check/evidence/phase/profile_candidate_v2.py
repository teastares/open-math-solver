"""第 276 轮主计分后分析，仅打开同一个组合程序的阶段时钟。"""
import gzip
import json
from pathlib import Path
import runpy
import os
import subprocess
import sys

import performance as perf

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[2]
PHASE = ROOT / ".tools/solver-r262-20261205/phase/diagnostic.py"
PARSER = ROOT / "knowledge/experiments/data/2026-12-03-normal-packed-recovery/evidence/profile/profile.py"
REF = HERE / "fresh-use-run"
OUTPUT = HERE / "phase-verified"
RAW = OUTPUT / "observations.jsonl.gz"
PINS = {
    PHASE: "6f79a71ce84f89946c897d9cc85110f6baa1abc05668e539883219d1670ec264",
    PARSER: "ede61e6c120c5fd5140593f912a3005e005b0f30c9e39f9133c4f640de9dbe85",
    REF / "replay-proof.json": "a7b3290b4008a2c637e34827f276ee5fc787ed5e393b0a92fdaf88078f98413d",
    HERE / "performance.py": "ecc92a1bc561ee48c4a2c326fd459af66a3e6f2395f943e62b5f9cac60d088dd",
}
require, sha, read, save = perf.require, perf.sha, perf.read, perf.save


def main():
    verify = sys.argv[1:] == ["--offline"]
    require(verify or len(sys.argv) == 1, "参数不符")
    require(all(sha(p) == digest for p, digest in PINS.items()), "引用证据有变化")
    proof = read(REF / "replay-proof.json")
    frozen = HERE / "fresh-use.json"
    require(proof["fully_identical"] and sha(REF / "runs.jsonl") == proof["raw_sha256"]
            and sha(frozen) == proof["plan_sha256"], "主评测未核验")
    plan, engine, comp = perf.make_plan("fresh-use", read(frozen)["matched_build_sha256"])
    require(engine.identical(plan, read(frozen)), "主计划不一致")
    sys.path.insert(0, str(ROOT / "scripts"))
    check = runpy.run_path(str(PARSER))["check_profile"]
    compare = runpy.run_path(str(PHASE))["exact_report"]
    if verify:
        require(read(OUTPUT / "summary.json")["raw_sha256"] == sha(RAW), "观察数据有变化")
    else:
        OUTPUT.mkdir()
    seen, errors, capture = set(), [], []
    with gzip.open(RAW, "rt" if verify else "xt", encoding="utf-8", newline="\n") as f, \
            (REF / "runs.jsonl").open(encoding="utf-8") as full:
        for job, ref in zip(plan["jobs"], map(json.loads, full), strict=True):
            if job["arm"] != "candidate":
                continue
            cmd = job["entry"]["command"].copy()
            require(cmd == ref["command"] and ref["quality_pass"] and ref["arm"] == "candidate", "参照无效")
            key = (ref["model_index"], ref["repetition"])
            require(key not in seen, "重复任务")
            seen.add(key)
            pos = cmd.index("--ipm-profile") + 1
            require(cmd[pos] == "off" and sha(Path(ref["input"])) == ref["model_sha256"], "输入变化")
            cmd[pos] = "on"
            if verify:
                row = json.loads(f.readline())
            else:
                actual = {**os.environ, **{k:v for k,v in ref["actual_child_environment"].items() if v is not None}}
                with engine.child_launch(engine.p, cmd, "candidate", job["environment"]) as env:
                    try:
                        p = subprocess.run(cmd, env=actual, capture_output=True, timeout=plan["wall_timeout"])
                        stdout, stderr, rc = p.stdout, p.stderr, p.returncode
                    except subprocess.TimeoutExpired as exc:
                        stdout, stderr, rc = exc.stdout or b"", exc.stderr or b"", None
                    row = dict(index=list(key), command=cmd, environment=env,
                               stdout=stdout.decode("utf-8","replace"), stderr=stderr.decode("utf-8","replace"),
                               returncode=rc)
                    print(json.dumps(row, ensure_ascii=False, allow_nan=False), file=f, flush=True)
            require(row["index"] == list(key) and row["command"] == cmd
                    and row["environment"] == ref["actual_child_environment"], "回放条件变化")
            try:
                require(row["returncode"] == ref["returncode"] == 0, "回放进程未正常完成")
                profile = check(row["stderr"])
                diff = compare(row, ref, comp)
                require(not diff, f"非时钟项不同 {diff[:3]}")
                capture.append(dict(index=list(key), used_krylov=ref["coupled_marker"]["krylov_completed"]>0,
                                    exclusive_ns={k:v["exclusive_ns"] for k,v in profile["stages"].items()},
                                    clock_reads=profile["clock_reads"]))
            except (ValueError, KeyError, TypeError) as exc:
                errors.append(dict(index=list(key), error=str(exc)))
        if verify:
            require(not f.readline(), "存在额外记录")
    engine.p.check_protected(plan)
    require(len(seen) == 182, "诊断任务不完整")
    total = {}
    for name, used in (("no_search",False),("search",True)):
        records = [r for r in capture if r["used_krylov"] == used]
        times = {s: sum(r["exclusive_ns"][s] for r in records)/1e6 for s in capture[0]["exclusive_ns"]} if records else {}
        total[name] = dict(runs=len(records), total_ms=sum(times.values()), exclusive_ms=times)
    summary = dict(round=276, scored=False, replay_sha256=sha(REF/"replay-proof.json"), raw_sha256=sha(RAW),
                   script_sha256=sha(Path(__file__)), matched=len(capture), errors=errors, groups=total, results=capture)
    if verify:
        require(read(OUTPUT/"summary.json") == summary, "离线复算不一致")
        save(OUTPUT/"replay.json", dict(round=276, identical=True, summary_sha256=sha(OUTPUT/"summary.json"),
                                         matched=summary["matched"], raw_sha256=sha(RAW)))
    else:
        save(OUTPUT/"summary.json",summary)
    print(summary["matched"], errors[:2])
    for key, v in total.items():
        print(key, v["runs"], v["total_ms"], sorted(v["exclusive_ms"].items(),key=lambda x:-x[1])[:9])


if __name__ == "__main__":
    main()
