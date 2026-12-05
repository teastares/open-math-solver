"""第 199 轮早选原始侧 Schur 的实际后端核验。"""
from hashlib import file_digest
from importlib.util import module_from_spec, spec_from_file_location
from pathlib import Path

ACTUAL = "early_primal_schur"
MARKER = "SMALL_PRIMAL_SCHUR"
SHARED_SHA = "1901c40affdc9ab1241626e6813703b69b259b1a221f6153dbb45193e264ec51"
COUNTS = {
    "setups", "eligible", "original_dimension", "reduced_dimension", "retained_rows", "short_columns",
    "long_columns", "assembly_pairs", "factor_nonzeros", "factors", "factors_succeeded", "solves",
    "solves_succeeded", "full_attempted", "full_succeeded",
}
PHASES = ("initialization", "iterations")
TRANSACTION = {"started", "accepted", "rejected", "retried", "restored"}
EARLY_OPTIONS = {
    "method": "homogeneous", "linear_solver": "normal_cholmod_aat", "small_primal_schur": False,
    "leaf_normal_elimination": False, "factor_reuse": False, "eliminate_singletons": True,
    "dynamic_regularization": False, "diagnostics": True,
}


def require(test, message):
    if not test:
        raise ValueError(message)


def is_count(value):
    return type(value) is int and 0 <= value <= 2**63 - 1


def route_options(report):
    options = report.get("options")
    ipm = options.get("ipm") if isinstance(options, dict) else None
    return isinstance(ipm, dict) and all(
        type(ipm.get(name)) is type(value) and ipm.get(name) == value for name, value in EARLY_OPTIONS.items())


def read_marker(stderr, strict_json):
    lines = [line for line in stderr.splitlines() if line.lstrip().split(None, 1)[:1] == [MARKER]]
    if not lines:
        return None
    prefix = MARKER + " "
    require(len(lines) == 1 and lines[0].startswith(prefix), "小型 Schur 标记重复或前缀不符")
    ledger = strict_json(lines[0][len(prefix):])
    require(type(ledger) is dict and set(ledger) == {"schema", *COUNTS, *PHASES}
            and type(ledger["schema"]) is int and ledger["schema"] == 1
            and all(is_count(ledger[key]) for key in COUNTS), "小型 Schur 账本字段或计数不符")
    require(0 < ledger["setups"] and ledger["eligible"] <= ledger["setups"]
            and ledger["factors_succeeded"] <= ledger["factors"]
            and ledger["solves_succeeded"] <= ledger["solves"]
            and ledger["full_succeeded"] <= ledger["full_attempted"] <= ledger["factors"],
            "小型 Schur 构造、分解或回代计数矛盾")
    if ledger["eligible"]:
        dimension = ledger["reduced_dimension"]
        require(0 < dimension == ledger["long_columns"] < ledger["original_dimension"]
                == ledger["retained_rows"] + ledger["short_columns"] + ledger["long_columns"]
                and ledger["factor_nonzeros"] <= dimension * (dimension + 1) // 2
                and (ledger["factors_succeeded"] or not ledger["factor_nonzeros"]),
                "小型 Schur 账本维数或因子存储不符")
    else:
        require(not any(ledger[key] for key in COUNTS - {"setups", "eligible"}), "未选择 Schur 却存在该后端工作")
    for phase in PHASES:
        counts = ledger[phase]
        require(type(counts) is dict and set(counts) == TRANSACTION and all(is_count(x) for x in counts.values())
                and counts["restored"] <= counts["retried"] <= counts["rejected"]
                and counts["accepted"] + counts["rejected"] <= counts["started"],
                "小型 Schur 方向事务计数矛盾")
    for key, bound in (("started", "factors_succeeded"), ("retried", "full_attempted"), ("restored", "full_succeeded")):
        require(sum(ledger[phase][key] for phase in PHASES) <= ledger[bound], "小型 Schur 方向事务缺少对应因子")
    return ledger


def early_work(report, ledger):
    require(report.get("backend") == "ipm" and route_options(report), "早选原始侧 Schur 使用了非冻结选项")
    names = ("ipm_kkt_dimension", "ipm_factor_nonzeros", "ipm_factorizations", "ipm_structural_fallbacks",
             "ipm_regularized_pivots", "ipm_iterations")
    require(all(is_count(report.get(key)) for key in names), "早选原始侧 Schur 公开维数或次数不符")
    dimension, storage, factors, fallbacks, pivots, iterations = (report[key] for key in names)
    require(ledger is not None and ledger["setups"] == ledger["eligible"] == 1
            and ledger["full_attempted"] == ledger["full_succeeded"] == fallbacks == pivots == 0,
            "早选原始侧 Schur 缺少一次直接选择或存在非零回退、正则主元")
    require(dimension == ledger["reduced_dimension"] and 0 < dimension ** 3 <= 8_000_000
            and storage == ledger["factor_nonzeros"] == dimension * (dimension + 1) // 2
            and factors == ledger["factors"] and 0 < ledger["factors_succeeded"],
            "早选原始侧 Schur 维数、三角存储或分解次数不符")
    if report.get("status") in {"optimal", "empty"}:
        require(ledger["factors_succeeded"] == factors and 0 < ledger["solves"] == ledger["solves_succeeded"]
                and ledger["initialization"]["accepted"] == 1 and ledger["iterations"]["accepted"] == iterations,
                "早选原始侧 Schur 已提交的初始化、迭代或回代与公开次数不符")


class Validator:
    def __init__(self, plan):
        shared = Path(plan["shared_validation_protocol"])
        with shared.open("rb") as stream:
            require(file_digest(stream, "sha256").hexdigest() == SHARED_SHA, "原共同校验器身份不符")
        spec = spec_from_file_location("r199_shared_validation", shared)
        self.shared = module_from_spec(spec)
        spec.loader.exec_module(self.shared)
        self.candidate = plan["candidate"]
        self.candidate_sha = plan["candidate_sha256"]
        require(plan["protected"][self.candidate] == self.candidate_sha, "候选未绑定保护散列")
        self.entries = {i: job["entry"] for i, job in enumerate(plan["jobs"]) if job["arm"] == "candidate"}
        require(len(self.entries) == 182 and all(entry["command"][0] == self.candidate for entry in self.entries.values()),
                "早选原始侧 Schur 验证仅适用于 182 条候选命令")
        base = self.shared.parent.base
        old_factor_path = base.valid_factor_path

        # 原协议模块通过独立导入保有自己的名称空间；只在其中登记新增的真实后端。
        def valid_factor_path(report, backend):
            if report.get("ipm_factor_backend") == ACTUAL:
                return backend == "ipm" and route_options(report)
            return old_factor_path(report, backend)
        base.valid_factor_path = valid_factor_path

    def candidate_identity(self, row):
        # 通用执行器在验证后才给记录附加 arm，实时阶段以冻结命令序号和二进制身份绑定。
        entry = self.entries.get(row.get("run_index"))
        if entry is None or row.get("arm", "candidate") != "candidate":
            return False
        if row.get("solver_sha256_before") != self.candidate_sha or row.get("solver_sha256_after") != self.candidate_sha:
            return False
        expected = dict(command=entry["command"], input=entry["input"], requested_backend=entry["backend"],
                        requested_variant=entry["variant"], model_index=entry["model_index"],
                        repetition=entry["repetition"], position_in_pair=entry["position_in_pair"])
        return all(self.shared.parent.base.typed_equal(row.get(key), value) for key, value in expected.items())

    def inspect_markers(self, stderr, variant):
        return self.shared.inspect_markers(stderr, variant)

    def examine(self, row):
        report = row.get("report")
        actual = report.get("ipm_factor_backend") if isinstance(report, dict) else None
        final_early = actual == ACTUAL
        if not final_early and not self.candidate_identity(row):
            return None
        ledger = None
        error = None
        try:
            ledger = read_marker(row["stderr"], self.shared.benchmark.strict_json)
            if final_early:
                require(self.candidate_identity(row), "早选原始侧 Schur 不属于冻结候选可执行文件或候选组")
                require(row.get("configuration_matches") is True, "早选原始侧 Schur 公开选项合同不一致")
                early_work(report, ledger)
        except (KeyError, TypeError, AttributeError, ValueError, OverflowError) as problem:
            error = str(problem)
        if not (ledger is not None or error is not None or final_early):
            return None
        return dict(model_index=row["model_index"], repetition=row["repetition"], actual_backend=actual,
                    final_early=final_early, ledger=ledger, ledger_error=error)

    def valid_process(self, row):
        observed = self.examine(row)
        return (observed is None or observed["ledger_error"] is None) and self.shared.valid_process(row)
