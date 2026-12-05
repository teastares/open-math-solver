"""扩展活动小型 Schur 分解的实际后端合同，沿用冻结的数值与资源验收。"""
from hashlib import file_digest
from importlib.util import module_from_spec, spec_from_file_location
from pathlib import Path
from types import SimpleNamespace

ROOT = Path("E:/Documents/codes/solver")
PARENT = ROOT / "knowledge/experiments/data/2026-10-12-halpern-ipm/v100-run.py"
PARENT_SHA = "ecd1f8eff16d24a74474817864d8fb86499d9174a82339beb3ea5ada134f8ccc"
MARKER_SOURCE = ROOT / "knowledge/experiments/data/2026-11-15-small-primal-schur/evidence/campaign.py"
MARKER_SHA = "116b819b629e50385994e1213d655bea94e54e8a5fec5b58e1ba651507a63e4c"


def load_frozen(path, expected, name):
    with path.open("rb") as stream:
        if file_digest(stream, "sha256").hexdigest() != expected:
            raise ValueError("校验器依赖散列不符 " + str(path))
    spec = spec_from_file_location(name, path)
    module = module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


parent = load_frozen(PARENT, PARENT_SHA, "r176_frozen_v100_validator")
marker_contract = load_frozen(MARKER_SOURCE, MARKER_SHA, "r176_frozen_r175_marker")
benchmark = parent.benchmark
marker_protocol = SimpleNamespace(benchmark=benchmark)


def __getattr__(name):
    # 原解析器、精度规则和账本帮助函数继续由冻结协议维护。
    return getattr(parent, name)


def valid_small_schur_path(row):
    report = row.get("report")
    if not isinstance(report, dict) or report.get("backend") != "ipm":
        return False
    common_options = report.get("options")
    if not isinstance(common_options, dict):
        return False
    options = common_options.get("ipm")
    if not isinstance(options, dict) or (
        options.get("linear_solver") != "normal_cholmod_aat"
        or options.get("method") != "homogeneous"
        or options.get("factor_reuse") is not False
    ):
        return False
    fallbacks = report.get("ipm_structural_fallbacks")
    if type(fallbacks) is not int or fallbacks <= 0:
        return False
    try:
        # 完成状态的结构账本在原 LP 质量判定之前也必须闭合。
        checked = dict(row, quality_pass=report.get("status") == "optimal")
        marker = marker_contract.read_marker(checked, True, marker_protocol)
        if marker is None:
            return False
        if (
            marker["eligible"] <= 0
            or marker["full_attempted"] != 0
            or marker["full_succeeded"] != 0
            or marker["reduced_dimension"] != report.get("ipm_kkt_dimension")
            or marker["factor_nonzeros"] != report.get("ipm_factor_nonzeros")
        ):
            return False
        if "small_schur" in row and not parent.base.typed_equal(row["small_schur"], marker):
            return False
        if "small_schur_error" in row and row["small_schur_error"] is not None:
            return False
        if "small_schur_environment" in row and row["small_schur_environment"] != {
            marker_contract.MODE: "live"
        }:
            return False
    except (AttributeError, KeyError, TypeError, ValueError, OverflowError):
        return False
    return True


def valid_base_process(row):
    """复用原基本合同，唯一新增的实际分解名称由上方结构账本验收。"""
    report = row.get("report")
    if row.get("error") is not None or not isinstance(report, dict) or type(row.get("returncode")) is not int:
        return False
    if type(report.get("schema_version")) is not int or report["schema_version"] != 1:
        return False
    known = {
        "optimal": (0, "resolved"), "empty": (0, "resolved"),
        "infeasible": (0, "resolved"), "unbounded": (0, "resolved"),
        "verification_failed": (3, "verification_failed"),
        "iteration_limit": (4, "incomplete"), "time_limit": (4, "incomplete"),
        "numerical_error": (4, "incomplete"),
    }
    status = report.get("status")
    if (
        not isinstance(status, str) or status not in known
        or (row["returncode"], row.get("classification")) != known[status]
        or benchmark.classify(row["returncode"], report) != row["classification"]
        or row.get("status") != status
    ):
        return False
    timings = report.get("timings")
    if not isinstance(timings, dict) or not all(
        benchmark.finite_real(timings.get(name)) and timings[name] >= 0
        for name in ("read_seconds", "solve_seconds", "verification_seconds", "total_seconds")
    ):
        return False
    backend = report.get("backend")
    options = report.get("options")
    if backend not in ("ipm", "highs") or not isinstance(options, dict):
        return False
    mode = None
    if backend == "ipm":
        ipm = options.get("ipm")
        if not isinstance(ipm, dict) or not isinstance(ipm.get("linear_accuracy"), str):
            return False
        mode = ipm["linear_accuracy"]
    if not parent.base.valid_counts(report, None, backend, mode) or not valid_small_schur_path(row):
        return False
    numerical, wall = row.get("numerical_seconds"), row.get("elapsed_wall_seconds")
    return (
        benchmark.finite_real(numerical) and numerical >= 0
        and benchmark.finite_real(wall) and wall > 0
    )


def valid_process(row):
    report = row.get("report")
    if not isinstance(report, dict) or report.get("ipm_factor_backend") != "small_primal_schur":
        return parent.valid_process(row)
    if (
        row.get("presolve_marker_error") is not None
        or row.get("coupled_marker_error") is not None
        or row.get("energy_marker_error") is not None
        or row.get("configuration_matches") is not True
        or not valid_base_process(row)
    ):
        return False
    if not (
        benchmark.valid_homogeneous_work(report)
        and benchmark.valid_homogeneous_scaled_work(report)
        and benchmark.valid_homogeneous_repair_work(report)
    ):
        return False
    coupled = row.get("coupled_marker")
    energy = row.get("energy_marker")
    return (
        (coupled is None or parent.valid_coupled_public(coupled, report, row.get("presolve_marker"), energy))
        and (energy is None or coupled is not None and parent.valid_energy_public(energy, coupled, report))
    )
