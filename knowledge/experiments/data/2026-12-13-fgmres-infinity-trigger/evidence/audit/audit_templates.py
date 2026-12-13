"""在独立输出目录显式打开弱链接函数失配诊断，保留正常与失败的编译日志。"""

from pathlib import Path
import hashlib
import json
import re
import subprocess


HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
AUDIT = HERE / "audit"


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def normalized(path):
    content = path.read_bytes()
    if not content.startswith(b"\x64\x86"):
        raise ValueError("对象不是 x64 COFF")
    return hashlib.sha256(content[:4] + b"\0" * 4 + content[8:]).hexdigest()


def evaluate(directory, label):
    proof = directory / "proof.json"
    obj = AUDIT / (label + ".obj")
    deps = AUDIT / (label + ".d")
    doc = json.loads(proof.read_text(encoding="utf-8"))
    if not doc["passed"] or sha(Path(doc["object"])) != doc["object_sha256"]:
        raise ValueError("编译原件变化")
    args = doc["compile_argv"].copy()
    for flag, output in (("-o", obj), ("-MT", obj), ("-MF", deps)):
        if args.count(flag) != 1:
            raise ValueError("编译命令无法隔离输出")
        args[args.index(flag)+1] = str(output)
    args.extend(["-mllvm", "-no-pgo-warn-mismatch-comdat-weak=false"])
    sources = {Path(path): digest for path, digest in doc["locked_inputs"].items()}
    def validate():
        if not all(sha(path) == digest for path, digest in sources.items()):
            raise ValueError("编译输入变化")
    validate()
    proc = subprocess.run(args, cwd=ROOT / "build/release", capture_output=True, timeout=180)
    validate()
    text = (proc.stdout + proc.stderr).decode("utf-8").replace("\r\n", "\n")
    log = AUDIT / (label + ".log")
    log.write_text(text, encoding="utf-8", newline="\n")
    errors = [ln for ln in text.splitlines() if "error:" in ln]
    mismatch = re.findall(r"hash mismatch\)\s+(\S+)\s+Hash = (\d+)", text)
    matched = proc.returncode == 0 and obj.is_file() and normalized(obj) == normalized(Path(doc["object"]))
    return dict(name=label, proof_sha256=sha(proof), log_sha256=sha(log), arguments=args,
                returncode=proc.returncode, errors=errors, hashes=mismatch, object_equivalent=matched)


if __name__ == "__main__":
    AUDIT.mkdir()
    items = []
    for folder, label in [(HERE / "strict-stock", "stock"),
                          (HERE.parent / "solver-r274-20261213/strict-candidate", "r274"),
                          (HERE / "strict-candidate", "r275-before"), (HERE / "fresh-candidate", "r275-after")]:
        item = evaluate(folder, label)
        items.append(item)
        print(label, item["returncode"], item["object_equivalent"], len(item["errors"]), len(item["hashes"]), flush=True)
    report = dict(round=275, scored=False, script_sha256=sha(Path(__file__)), compilations=items)
    (AUDIT / "verification.json").write_text(json.dumps(report, indent=2, ensure_ascii=False) + "\n",
                                            encoding="utf-8", newline="\n")
