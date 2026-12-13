"""将同批提速拆分到每题，始终采用全样本分母。正号代表候选节省时间。"""

import argparse
import gzip
import hashlib
import json
import math
from pathlib import Path


def require(ok):
    if not ok:
        raise ValueError("原件、配对或时间归因不一致")


def calculate(public):
    receipt = json.loads((public / "replay-proof.json").read_text(encoding="utf-8"))
    content = (public / "summary.json").read_bytes()
    raw = gzip.decompress((public / "runs.jsonl.gz").read_bytes())
    require(receipt["fully_identical"] and hashlib.sha256(content).hexdigest() == receipt["summary_sha256"]
            and hashlib.sha256(raw).hexdigest() == receipt["raw_sha256"])
    value = json.loads(content)
    n, r, shift = value.get("model_count", 91), value.get("repeats", 2), value["sgm_shift_seconds"]
    require((n, r, shift) == (91, 2, 10) and value["threads"] == 1 and value["all_quality_pass"])
    increment = value["stage"] == "paired_increment"
    pairs = {(pair["model_index"], pair["repetition"]): pair for pair in value.get("matched_pairs", [])}
    rows = {}
    for j, row in enumerate(map(json.loads, raw.splitlines())):
        k = row["arm"], row["model_index"], row["repetition"]
        require(k not in rows and row["quality_pass"] and row["run_index"] == j)
        rows[k] = row
    if increment:
        require(len(rows) == 2 * n * r and value["exact_pairs"] == n * r and not value["differences"])
    else:
        require(len(rows) == 4 * n * r and len(pairs) == n * r)
    s, c = (value["arms"][k]["wall_sgm10_seconds"] for k in ("stock", "candidate"))
    def slope(a, b):
        return (a - b) / math.log1p((a - b) / (shift + b)) if a != b else a + shift
    factor = 1000 * slope(s, c) / (n * r)
    per_model = []
    for i in range(n):
        gains, changed, work, pieces = [], [], [], []
        for j in range(r):
            stock, trial = (rows[k, i, j] for k in ("stock", "candidate"))
            require(stock["model_sha256"] == trial["model_sha256"])
            a, b = (x["elapsed_wall_seconds"] for x in (stock, trial))
            f = factor / slope(a, b)
            gains.append((a - b) * f)
            sub = {key: (stock["report"]["timings"][key] - trial["report"]["timings"][key]) * f
                   for key in ("read_seconds", "solve_seconds", "verification_seconds")}
            sub["remaining"] = gains[-1] - math.fsum(sub.values())
            pieces.append(sub)
            changed.append(False if increment else not pairs[i, j]["candidate_stock_exact"])
            work.append(stock["coupled_marker"]["krylov_completed"] - trial["coupled_marker"]["krylov_completed"])
        per_model.append(dict(model_index=i, changed=changed, saved_krylov=work,
                              saved_ms=math.fsum(gains), per_repeat_ms=gains,
                              stages_ms={k: math.fsum(p[k] for p in pieces) for k in pieces[0]}))
    def group(subset):
        return dict(models=len(subset), saved_ms=math.fsum(item["saved_ms"] for item in subset),
                    krylov_saved=sum(sum(item["saved_krylov"]) for item in subset),
                    stage_savings_ms={k: math.fsum(item["stages_ms"][k] for item in subset)
                                      for k in per_model[0]["stages_ms"]})
    total = group(per_model)
    require(abs(total["saved_ms"] - 1000 * (s - c)) < 1.e-8)
    require(abs(total["saved_ms"] - math.fsum(total["stage_savings_ms"].values())) < 1.e-8)
    top = max(per_model, key=lambda x: x["saved_ms"])
    groups = {}
    for m in per_model:
        i = m["model_index"]
        used = any(rows[arm, i, j]["coupled_marker"]["krylov_completed"]
                   for j in range(r) for arm in ("stock", "candidate"))
        groups.setdefault("search" if used else "no_search", []).append(m)
    return dict(round=value["round"], stage=value["stage"], denominator=n*r,
                groups={k: group(items) for k,items in groups.items()},
                replay_sha256=hashlib.sha256((public / "replay-proof.json").read_bytes()).hexdigest(),
                all_models=total, changed=group([m for m in per_model if any(m["changed"])]),
                unchanged=group([m for m in per_model if not any(m["changed"])]),
                largest=top, others=group([m for m in per_model if m is not top]),
                faster=sum(m["saved_ms"] > 0 for m in per_model),
                both_faster=sum(min(m["per_repeat_ms"]) > 0 for m in per_model), per_model=per_model)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("public", type=Path)
    args = parser.parse_args()
    print(json.dumps(calculate(args.public), indent=2, allow_nan=False))
