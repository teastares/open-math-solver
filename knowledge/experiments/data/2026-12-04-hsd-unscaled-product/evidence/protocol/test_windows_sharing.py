"""Exercise the R205 read handles without running any LP process."""
from contextlib import contextmanager
import ctypes
import gzip
import json
import os
from pathlib import Path
import shutil
import subprocess
from tempfile import TemporaryDirectory
from types import SimpleNamespace
from unittest.mock import patch

import performance as perf
from windows_sharing import (
    FILE_ATTRIBUTE_NORMAL, FILE_SHARE_READ, INVALID_HANDLE_VALUE, OPEN_EXISTING,
    hold_readonly, kernel_functions,
)

GENERIC_WRITE = 0x40000000
DELETE = 0x00010000
FILE_SHARE_WRITE = 0x00000002
FILE_SHARE_DELETE = 0x00000004
ERROR_SHARING_VIOLATION = 32


def forbidden_access(path, access):
    open_file, close = kernel_functions()
    handle = open_file(str(path), access, FILE_SHARE_READ | FILE_SHARE_WRITE | FILE_SHARE_DELETE,
                       None, OPEN_EXISTING, FILE_ATTRIBUTE_NORMAL, None)
    if handle != INVALID_HANDLE_VALUE:
        close(handle)
        raise AssertionError(f"write or delete access unexpectedly available for {path}")
    assert ctypes.get_last_error() == ERROR_SHARING_VIOLATION


def test_direct(root):
    sample = root / "sample.gz"
    sample.write_bytes(gzip.compress(b"unchanged archive sample"))
    with hold_readonly([sample, sample]):
        assert gzip.decompress(sample.read_bytes()) == b"unchanged archive sample"
        forbidden_access(sample, GENERIC_WRITE)
        forbidden_access(sample, DELETE)
        replacement = root / "replacement.gz"
        try:
            sample.rename(replacement)
        except PermissionError:
            assert sample.is_file() and not replacement.exists()
        else:
            raise AssertionError("archive renamed under its read-share-only handle")
    sample.write_bytes(b"write recovered")
    assert sample.read_bytes() == b"write recovered"


def test_run(root):
    arms = ("baseline", "candidate", "highs")
    plan = dict(preflight_only=False, executable_share_mode=perf.SHARE_POLICY, protected={}, jobs=[])
    system_exe = Path(os.environ["SystemRoot"]) / "System32/whoami.exe"
    for arm in arms:
        path = root / f"{arm}.exe"
        shutil.copyfile(system_exe, path)
        identity = perf.sha(path)
        plan[arm] = str(path)
        plan[arm + "_sha256"] = identity
        plan["protected"][str(path)] = identity
        plan["jobs"].append(dict(entry=dict(command=[str(path)])))
    plan_path = root / "stub-plan.json"
    plan_path.write_text(json.dumps(plan), encoding="utf-8")
    rows = []

    def execute(job, supplied, index, validator, protocol):
        assert supplied is plan and validator == "frozen validator"
        for path in supplied["protected"]:
            forbidden_access(path, GENERIC_WRITE)
            forbidden_access(path, DELETE)
        command = job["entry"]["command"]
        subprocess.run([*command, "/?"], capture_output=True, timeout=10, check=True)
        # A live hash mismatch must still make it through to the evidence unchanged.
        row = dict(index=index, quality_pass=index != 1,
                   quality_failure="solver_changed_or_unavailable" if index == 1 else None)
        rows.append(row)
        return row

    def check_protected(supplied):
        assert supplied is plan
        for path, digest in supplied["protected"].items():
            forbidden_access(path, GENERIC_WRITE)
            assert perf.sha(path) == digest

    p = SimpleNamespace(load_validator=lambda _: "frozen validator", check_protected=check_protected,
                        save=lambda path, value: path.write_text(json.dumps(value), encoding="utf-8"))
    ctx = dict(base=SimpleNamespace(ARMS=arms), protocol=p, campaign=SimpleNamespace(execute=execute))
    output = root / "output"
    with patch.object(perf, "analyze", side_effect=lambda *args: dict(observed=args[1])) as analyze:
        perf.run(ctx, plan, plan_path, output)
        analyze.assert_called_once()
    assert [json.loads(line) for line in (output / "runs.jsonl").read_text().splitlines()] == rows
    assert json.loads((output / "summary.json").read_text())["observed"] == rows
    for path in plan["protected"]:
        with Path(path).open("r+b") as stream:
            assert stream.read(2) == b"MZ"

    refused = root / "refused"
    with Path(plan["candidate"]).open("r+b"):
        with patch.object(perf, "analyze", side_effect=AssertionError("unexpected analysis after sharing conflict")):
            try:
                perf.run(ctx, plan, plan_path, refused)
            except OSError as error:
                assert error.winerror == ERROR_SHARING_VIOLATION
            else:
                raise AssertionError("an incompatible writer did not stop the batch")
    assert not refused.exists() and len(rows) == 3


if __name__ == "__main__":
    scratch = Path(__file__).resolve().parent
    with TemporaryDirectory(prefix="sharing-test-", dir=scratch) as name:
        root = Path(name).resolve(strict=True)
        assert root.parent == scratch
        test_direct(root)
        test_run(root)
    print(json.dumps(dict(passed=True, windows_share_read=True, write_delete_rename_denied=True,
                          benign_launches=3, public_solves=0, preserves_failed_run=True,
                          refuses_preexisting_writer_before_creating_results=True)))
