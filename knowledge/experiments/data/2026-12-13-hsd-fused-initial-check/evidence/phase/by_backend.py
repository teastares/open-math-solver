"""仅对第 276 轮非计分阶段观察按实际分解后端拆分，保留两次重复。"""
import gzip
import hashlib
import json
from pathlib import Path


def require(ok, reason):
    if not ok:
        raise ValueError(reason)


def sha(file):
    return hashlib.sha256(file.read_bytes()).hexdigest()


def load(file):
    return json.loads(file.read_text(encoding="utf-8"))


def calculate(folder):
    raw = folder / "observations.jsonl.gz"
    summary = folder / "summary.json"
    receipt = load(folder / "replay.json")
    data = load(summary)
    require(receipt["identical"] and receipt["summary_sha256"] == sha(summary)
            and receipt["raw_sha256"] == data["raw_sha256"] == sha(raw), "诊断复算凭据失配")
    require(not data["errors"] and not data["scored"] and data["matched"] == 182
            and data["round"] == 276, "观察不完整")
    reference = {tuple(r["index"]): r for r in data["results"]}
    require(len(data["results"]) == len(reference) == 182, "索引重复")
    groups = {}
    with gzip.open(raw, "rt", encoding="utf-8") as stream:
        for row in map(json.loads, stream):
            key = tuple(row["index"])
            stage = reference.pop(key)
            report = json.loads(row["stdout"])
            group = "search" if stage["used_krylov"] else "no_search"
            backend = report["ipm_factor_backend"]
            item = groups.setdefault(group, {}).setdefault(backend, dict(
                indices=[], structural_fallbacks=0, exclusive_ns={}))
            item["indices"].append(list(key))
            item["structural_fallbacks"] += report["ipm_structural_fallbacks"]
            for name, ns in stage["exclusive_ns"].items():
                times = item["exclusive_ns"]
                times[name] = times.get(name, 0) + ns
    require(not reference, "观察缺项")
    for group, total in data["groups"].items():
        items = list(groups[group].values())
        require(sum(len(x["indices"]) for x in items) == total["runs"], "分组次数不一致")
        for name, ms in total["exclusive_ms"].items():
            ns = sum(x["exclusive_ns"][name] for x in items)
            require(abs(ns / 1e6 - ms) < 1e-8, "阶段合计不一致")
    return dict(round=276, scored=False, replay_sha256=sha(folder / "replay.json"), groups=groups)


if __name__ == "__main__":
    print(json.dumps(calculate(Path(__file__).resolve().parent), indent=2, sort_keys=True))
