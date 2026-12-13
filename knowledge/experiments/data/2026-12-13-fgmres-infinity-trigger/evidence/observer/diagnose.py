"""只读重放首个重复，分离 FGMRES 额外检查与原定检查。所有计时仅供计分程序使用。"""

import argparse
import gzip
import hashlib
import json
import math
import os
from pathlib import Path
import subprocess


HERE = Path(__file__).resolve().parent
BUILD = HERE / "unprofiled-candidate"
PRIMARY = HERE.parent / "solver-r275-20261213/public"
BUILD_SHA = "5e377efb962f7c4d73388e5da2a05ff08ba22e0c03dd4e2c81b4e43e01f5a0e3"


def sha(path):
    with path.open("rb") as stream:
        return hashlib.file_digest(stream, "sha256").hexdigest()


def check(value, message):
    if not value:
        raise ValueError(message)


def load(path):
    return json.loads(path.read_text(encoding="utf-8"))


def save(path, data):
    with path.open("x", encoding="utf-8", newline="\n") as f:
        print(json.dumps(data, ensure_ascii=False, allow_nan=False, indent=2), file=f)


def parse(lines):
    steps = []
    for line in lines.splitlines():
        if line.startswith("R275_STEP "):
            _, col, dim, gamma, allowed, scheduled, extra = line.split()
            col, dim, gamma = int(col), int(dim), float(gamma)
            eligible = allowed == "1" and scheduled == "0" and 1 < abs(gamma) <= math.sqrt(dim)
            check(not extra == "1" or eligible, "不符合筛选条件的额外触发")
            steps.append(dict(column=col, dimension=dim, gamma=gamma, eligible=eligible,
                              scheduled=scheduled == "1", extra=extra == "1"))
        elif line.startswith("R275_CHECK "):
            _, strict, forcing, measure, scaled = line.split()
            check(steps and steps[-1]["extra"] and "outcome" not in steps[-1], "额外真验次序")
            steps[-1].update(strict_ratio=float(measure), weighted_ratio=float(scaled),
                             outcome="strict" if strict == "1" else "forced" if forcing == "1" else "rejected")
    check(all(t["extra"] == ("outcome" in t) for t in steps), "有额外检查未获得结果")
    return steps


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--mode", choices=("strict", "fresh-use"), required=True)
    parser.add_argument("--replay", required=True)
    parser.add_argument("--offline", action="store_true")
    args = parser.parse_args()
    source = PRIMARY / (args.mode + "-run")
    receipt = source / "replay-proof.json"
    plan = PRIMARY / (args.mode + ".json")
    proof = BUILD / "proof.json"
    raw = source / "runs.jsonl"
    check(sha(proof) == BUILD_SHA and sha(receipt) == args.replay, "构建或复算凭据变化")
    build = load(proof)
    exe = Path(build["exe"])
    replay = load(receipt)
    check(build["passed"] and sha(exe) == build["exe_sha256"] and replay["fully_identical"]
          and replay["round"] == 275 and sha(raw) == replay["raw_sha256"]
          and sha(plan) == replay["plan_sha256"], "原件散列不符")
    jobs = load(plan)["jobs"]
    archive = HERE / "observations.jsonl.gz"
    if args.offline:
        check(load(HERE / "summary.json")["archive_sha256"] == sha(archive), "观察原件变化")
    measurements = []
    with raw.open(encoding="utf-8") as rows, gzip.open(
            archive, "rt" if args.offline else "xt", encoding="utf-8", newline="\n") as file:
        for index, (row, job) in enumerate(zip(map(json.loads, rows), jobs, strict=True)):
            check(index == row["run_index"] and job["entry"]["command"] == row["command"], "计分次序变化")
            if row["arm"] != "candidate" or row["repetition"] != 0:
                continue
            model = Path(row["input"])
            check(sha(model) == row["model_sha256"] == job["entry"]["sha256"], "模型散列不同")
            cmd = [str(exe), *row["command"][1:]]
            env = os.environ.copy()
            for key, value in row["actual_child_environment"].items():
                if value is None:
                    env.pop(key, None)
                else:
                    env[key] = value
            if args.offline:
                observed = json.loads(file.readline())
            else:
                try:
                    proc = subprocess.run(cmd, env=env, capture_output=True, timeout=35)
                    observed = dict(index=index, returncode=proc.returncode, stdout=proc.stdout.decode("utf-8"),
                                    stderr=proc.stderr.decode("utf-8"))
                except subprocess.TimeoutExpired as error:
                    observed = dict(index=index, returncode=None, stdout=(error.stdout or b"").decode("utf-8", "replace"),
                                    stderr=(error.stderr or b"").decode("utf-8", "replace"))
                print(json.dumps(observed, ensure_ascii=False, allow_nan=False), file=file, flush=True)
            check(observed["index"] == index and sha(model) == row["model_sha256"], "回放次序或模型变化")
            item = {"model_index": row["model_index"], "matched": False, "steps": []}
            measurements.append(item)
            try:
                report = json.loads(observed["stdout"])
                expected = row["report"].copy()
                expected.pop("timings")
                report.pop("timings")
                marker, = [json.loads(x.split(" ", 1)[1]) for x in observed["stderr"].splitlines()
                           if x.startswith("V100_COUPLED ")]
                events = parse(observed["stderr"])
                check(row["quality_pass"] and observed["returncode"] == 0 and report == expected
                      and marker == row["coupled_marker"] and len(events) == marker["krylov_completed"],
                      "非计时报告、计数或验收不一致")
                item.update(matched=True, steps=events)
            except (ValueError, KeyError, TypeError) as exc:
                item["error"] = str(exc)
        if args.offline:
            check(not file.readline(), "观察记录多余")
    check(sha(exe) == build["exe_sha256"] and sha(raw) == replay["raw_sha256"]
          and sorted(v["model_index"] for v in measurements) == list(range(91)), "观察覆盖或原件变化")
    steps = [s for v in measurements for s in v["steps"]]
    stats = dict(models=len(measurements), matched_models=sum(m["matched"] for m in measurements), steps=len(steps),
                 scheduled=sum(s["scheduled"] for s in steps), eligible=sum(s["eligible"] for s in steps),
                 extra=sum(s["extra"] for s in steps),
                 models_with_extra=sum(any(s["extra"] for s in m["steps"]) for m in measurements),
                 outcomes={kind: sum(s.get("outcome") == kind for s in steps)
                           for kind in ("strict", "forced", "rejected")})
    summary = dict(round=275, scored=False, primary_replay_sha256=sha(receipt), build_proof_sha256=sha(proof),
                   driver_sha256=sha(Path(__file__)), archive_sha256=sha(archive), stats=stats, measurements=measurements)
    if args.offline:
        check(load(HERE / "summary.json") == summary, "独立重算不一致")
        save(HERE / "replay.json", dict(round=275, identical=True, summary_sha256=sha(HERE / "summary.json"),
                                         stats=stats))
    else:
        save(HERE / "summary.json", summary)
    print(stats)


if __name__ == "__main__":
    main()
