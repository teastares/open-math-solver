"""按是否进入搜索和非计时轨迹分组，核算相对 HiGHS 的整题与求解差值。"""
import gzip
import json
import math
from pathlib import Path
from attribution import calculate, require

folder = Path(__file__).resolve().parent
public = folder / "public"
prior = calculate(public)
require(prior == json.loads((folder / "attribution.json").read_text(encoding="utf-8")))
groups = {}
with gzip.open(public / "runs.jsonl.gz", "rt", encoding="utf-8") as stream:
    data = {(r["model_index"], r["repetition"], r["arm"]): r for r in map(json.loads, stream)}
for item in prior["per_model"]:
    i = item["model_index"]
    used = any(data[i, j, arm]["coupled_marker"]["krylov_completed"] for j in range(2)
               for arm in ("stock", "candidate"))
    key = "changed" if any(item["changed"]) else "unchanged_search" if used else "no_search"
    groups.setdefault(key, []).append(i)
rows = {}
for tested in ["baseline", "candidate"]:
    def wall(i, j, side):
        return data[i, j, side]["quality_penalized_wall_seconds"]
    def mean(side):
        return 10 * math.expm1(math.fsum(math.log1p(wall(i, j, side)/10)
                                        for i in range(91) for j in range(2))/182)
    def slope(a, b):
        return (a-b)/math.log1p((a-b)/(10+b)) if a != b else 10+a
    a, b = mean(tested), mean("highs")
    factor = slope(a, b)*1000/182
    values = {}
    for name, indices in groups.items():
        gaps, solves, checks, factors = [], [], [], []
        for i in indices:
            for j in range(2):
                x, y = wall(i, j, tested), wall(i, j, "highs")
                scale = factor / slope(x, y)
                gaps.append(scale*(x-y))
                row, ref = data[i, j, tested], data[i, j, "highs"]
                solves.append(scale*(row["report"]["timings"]["solve_seconds"] -
                                     ref["report"]["timings"]["solve_seconds"]))
                checks.append(row["coupled_marker"]["true_checks_completed"])
                factors.append(row["report"]["ipm_factorizations"])
        values[name] = dict(models=len(indices), pairs=len(gaps), gap_ms=math.fsum(gaps),
                            solve_gap_ms=math.fsum(solves), checks=sum(checks), factors=sum(factors))
    require(sum(v["pairs"] for v in values.values()) == 182)
    require(abs(math.fsum(v["gap_ms"] for v in values.values()) - (a-b)*1000) < 1e-8)
    rows[tested] = dict(gap_ms=(a-b)*1000, groups=values)
print(json.dumps(dict(round=prior["round"], replay_sha256=prior["replay_sha256"],
                      model_indices=groups, against_highs=rows), indent=2, allow_nan=False))
