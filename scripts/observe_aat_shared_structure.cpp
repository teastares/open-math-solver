// 独立显式构建的只符号观测工具；复用正式读取、参数解析及KKT构造，不启动数值迭代。
#include <cctype>
#include <mutex>

#define main solver_observer_unused_main
#define wmain solver_observer_unused_wmain
#include "../src/main.cpp"
#undef main
#undef wmain

#include "../src/ipm.cpp"
// 两个正式CPP的匿名命名空间均含elapsed；仅对读取器源内的同名辅助函数改名。
#define elapsed solver_observer_reader_elapsed
#include "../src/highs_backend.cpp"
#undef elapsed

namespace aat_shared_observer {
using Clock = std::chrono::steady_clock;
namespace presolve = solver::detail::ipm_presolve;
namespace aat = solver::detail::cholmod_aat;

double seconds(Clock::time_point start) {
  return std::chrono::duration<double>(Clock::now() - start).count();
}
struct PaidStage {
  double& paid;
  Clock::time_point begin = Clock::now();
  ~PaidStage() noexcept { paid += seconds(begin); }
};
struct ReadAttempt {
  bool fixed_format = false;
  std::optional<int> status;
  solver::ReadDiagnostics diagnostics;
};
struct Observation {
  std::string status = "error", stage = "arguments";
  std::optional<std::string> error;
  bool core_started = false, core_completed = false, kkt_constructed = false;
  bool early_not_inspected = false;
  std::optional<presolve::Dimensions> canonical_dims;
  std::optional<solver::detail::NormalAatStructureStats> stats;
  presolve::Stats presolve_stats;
  std::vector<ReadAttempt> reads;
  double read_seconds = 0, canonicalize_seconds = 0, kkt_setup_seconds = 0;
  double query_seconds = 0, inspection_seconds = 0, total_seconds = 0;
};

solver::Model read_model(const Arguments& args, Observation& observation) {
  const PaidStage read_fee{observation.read_seconds};
  solver::check_options(args.options);
  auto extension = args.input.extension().string();
  std::transform(extension.begin(), extension.end(), extension.begin(),
      [](unsigned char value) { return static_cast<char>(std::tolower(value)); });
  if ((extension != ".mps" && extension != ".lp") || !std::filesystem::is_regular_file(args.input))
    throw std::invalid_argument("只符号观测要求存在的未压缩.mps或.lp普通文件");
  Highs::resetGlobalScheduler(true);
  const auto filename = solver::backend_path(args.input);
  // 每次尝试单独保存正式回调的全部标志；重读不会覆盖首读的格式切换证据。
  observation.reads.reserve(2);
  std::unique_ptr<Highs> reader;
  HighsStatus status = HighsStatus::kError;
  for (int attempt = 0; attempt != 2; ++attempt) {
    observation.reads.push_back({attempt != 0, std::nullopt, {}});
    auto& saved = observation.reads.back();
    reader = solver::make_reader(args.options, saved.diagnostics, saved.fixed_format);
    status = reader->readModel(filename);
    saved.status = static_cast<int>(status);
    const auto& diagnostics = saved.diagnostics;
    const bool reread = attempt == 0 && extension == ".mps" && status != HighsStatus::kError &&
        diagnostics.fixed_format_switch && !diagnostics.other_warning &&
        !diagnostics.error && !diagnostics.finite_data_replaced_by_infinity;
    if (!reread) break;
    // 先释放回调持有者；下一次使用新的正式读取器及独立诊断对象。
    reader.reset();
  }
  const auto& diagnostics = observation.reads.back().diagnostics;
  if (status == HighsStatus::kError || diagnostics.error)
    throw std::invalid_argument("HiGHS 无法读取模型；请检查格式和模型语义");
  if (diagnostics.finite_data_replaced_by_infinity)
    throw std::invalid_argument("读取器将有限界或目标系数转换为无穷，首版拒绝该模型；请调整模型尺度");
  if (status != HighsStatus::kOk || diagnostics.warning)
    throw std::invalid_argument("模型读取产生警告，已拒绝观测以避免静默修改或丢失模型语义");
  auto model = solver::convert_model(*reader);
  solver::set_option(*reader, "output_flag", false);
  return model;
}

solver::SolveResult inspect_core(const solver::Model& model, const solver::SolveOptions& options,
    Clock::time_point start, Observation& observation) {
  if (observation.core_started) throw std::runtime_error("只符号观测核心被重复调用");
  observation.core_started = true;
  auto result = presolve::make_shell(model);
  result.status = result.backend_status = "iteration_limit";
  result.message = "仅构造正式KKT符号，不启动初始化、数值分解或优化迭代";
  try {
    observation.stage = "canonicalize";
    const auto cone = [&] {
      const PaidStage fee{observation.canonicalize_seconds};
      return solver::canonicalize(model, options, start);
    }();
    observation.canonical_dims = presolve::Dimensions{
        static_cast<std::int64_t>(cone.costs.size()), static_cast<std::int64_t>(cone.rhs.size()),
        static_cast<std::int64_t>(cone.values.size())};
    result.ipm_eliminated_fixed_variables = static_cast<std::int64_t>(model.costs.size() - cone.costs.size());
    result.ipm_presolved_singleton_rows = cone.presolved_singleton_rows;
    result.ipm_presolved_fixed_columns = static_cast<std::int64_t>(cone.presolved_fixed_columns.size());
    // 空变量且已恢复固定列时，正式核心可能在KKT之前完成终验；不在本工具伪造该过程。
    if (cone.costs.empty() && !cone.presolved_fixed_columns.empty()) {
      observation.early_not_inspected = true;
      observation.core_completed = true;
      return result;
    }
    observation.stage = "kkt_setup";
    std::optional<solver::KktFactor> factor;
    {
      const PaidStage fee{observation.kkt_setup_seconds};
      factor.emplace(cone, options, start, result);
    }
    observation.kkt_constructed = true;
    observation.stage = "query";
    {
      const PaidStage fee{observation.query_seconds};
      observation.stats = factor->inspect_aat_structure([&] { solver::check_budget(options, start); });
    }
    solver::check_budget(options, start);
    observation.core_completed = true;
    return result;
  } catch (const solver::BudgetExpired&) {
    observation.status = "time_limit";
    observation.error = "只符号观测共享时间预算耗尽";
    throw presolve::Expired{};
  } catch (const std::exception& error) {
    observation.status = "error";
    observation.error = error.what();
    throw;
  } catch (...) {
    observation.status = "error";
    observation.error = "只符号观测出现未知异常";
    throw;
  }
}

solver::SolveResult inspect_model(const solver::Model& model, const Arguments& args, Observation& observation) {
  const auto start = Clock::now();
  const PaidStage inspection_fee{observation.inspection_seconds};
  const auto& options = args.options;
  const presolve::OptionsScope presolve_options(options.ipm.presolve);
  const solver::detail::ipm_crossover::OptionsScope crossover_options(
      options.ipm.crossover, options.ipm.warm_dual_cleanup);
  const solver::detail::small_primal_schur_live::Scope small_scope(false, false);
  const solver::detail::leaf_normal_live::Scope leaf_scope(false, false);
  const presolve::ScopedOracle isolation(nullptr);
  solver::validate_options(options);
  const auto errors = solver::validate_model(model);
  if (!errors.empty()) throw std::invalid_argument("模型无效：" + errors.front());
  if (solver::is_mip(model)) throw std::invalid_argument("只符号观测仅支持连续LP");
  solver::check_budget(options, start);
  observation.stage = "presolve";
  auto result = options.ipm.presolve ? presolve::control(model, options, start, observation.presolve_stats,
      [&](const solver::Model& selected, const solver::SolveOptions& selected_options, Clock::time_point selected_start) {
        return inspect_core(selected, selected_options, selected_start, observation);
      }) : inspect_core(model, options, start, observation);
  if (observation.presolve_stats.route == std::string_view("empty"))
    observation.early_not_inspected = true;
  if (observation.status == "time_limit" || result.status == "time_limit") {
    observation.status = "time_limit";
    if (!observation.error) observation.error = result.message;
  } else if (result.status == "error" || observation.error) {
    observation.status = "error";
    if (!observation.error) observation.error = result.message;
  } else if (observation.core_completed || observation.early_not_inspected) {
    observation.status = observation.early_not_inspected ? "early_not_inspected" : "complete";
    observation.stage = "complete";
  } else {
    observation.status = "error";
    observation.error = "预处理结束但没有完成符号观测";
  }
  // 即使原生预处理约化到空并真实postsolve，工具也不向调用者提供最优候选。
  presolve::clear_coordinate_quality(result);
  if (observation.status == "complete" || observation.status == "early_not_inspected")
    result.status = result.backend_status = "iteration_limit";
  result.message = "只符号结构观测；未调用自主初始化、数值分解或优化迭代；原生空约化工作见presolve账本";
  return result;
}

void emit_stats(std::FILE* stream, const std::optional<solver::detail::NormalAatStructureStats>& value) {
  if (!value) { std::fputs("null", stream); return; }
  const auto& s = value->sharing;
  std::fprintf(stream, "{\"xsize\":%llu,\"status\":", static_cast<unsigned long long>(value->xsize));
  presolve::quote(stream, aat::shared_structure_status_name(s.status));
  std::fprintf(stream, ",\"counts_complete\":%s,\"bytes_complete\":%s",
      s.counts_complete ? "true" : "false", s.bytes_complete ? "true" : "false");
#define EMIT_COUNT(field) std::fprintf(stream, ",\"" #field "\":%llu", static_cast<unsigned long long>(s.field))
  EMIT_COUNT(nrow); EMIT_COUNT(ncol); EMIT_COUNT(p); EMIT_COUNT(t); EMIT_COUNT(u); EMIT_COUNT(s);
  EMIT_COUNT(groups); EMIT_COUNT(shareable_groups); EMIT_COUNT(max_group_length);
  EMIT_COUNT(flat_bytes); EMIT_COUNT(shared_bytes); EMIT_COUNT(shared_peak_bytes); EMIT_COUNT(row_map_bytes);
#undef EMIT_COUNT
  std::fputc('}', stream);
}

void emit(const Arguments& args, const solver::SolveResult& result, const Observation& observation) {
  auto* out = stdout;
  std::fputs("{\"schema_version\":1,\"kind\":\"aat_shared_structure\",\"diagnostic_only\":true,\"symbolic_only\":true,\"status\":", out);
  presolve::quote(out, observation.status);
  std::fputs(",\"stage\":", out); presolve::quote(out, observation.stage);
  std::fputs(",\"error\":", out); presolve::json(out, observation.error);
  std::fputs(",\"input\":", out); presolve::quote(out, path_string(args.input));
  std::fputs(",\"report\":", out); const auto serialized = report(args, result);
  std::fwrite(serialized.data(), 1, serialized.size(), out);
  std::fputs(",\"presolve\":", out); presolve::write_diagnostics(out, observation.presolve_stats);
  std::fprintf(out, ",\"stats_available\":%s,\"stats\":", observation.stats ? "true" : "false");
  emit_stats(out, observation.stats);
  std::fputs(",\"canonical_dims\":", out); presolve::json_dimensions(out, observation.canonical_dims);
  std::fprintf(out, ",\"core_started\":%s,\"core_completed\":%s,\"kkt_constructed\":%s,\"early_not_inspected\":%s,\"explicit_highs_lp_solve_calls\":0,\"numeric_factorizations\":0,\"read_attempts\":%zu,\"read_diagnostics\":[",
      observation.core_started ? "true" : "false", observation.core_completed ? "true" : "false",
      observation.kkt_constructed ? "true" : "false", observation.early_not_inspected ? "true" : "false",
      observation.reads.size());
  for (std::size_t index = 0; index < observation.reads.size(); ++index) {
    if (index) std::fputc(',', out);
    const auto& r = observation.reads[index]; const auto& d = r.diagnostics;
    std::fprintf(out, "{\"fixed_format\":%s,\"status\":", r.fixed_format ? "true" : "false");
    presolve::json(out, r.status);
    std::fprintf(out, ",\"warning\":%s,\"fixed_format_switch\":%s,\"other_warning\":%s,\"error\":%s,\"finite_data_replaced_by_infinity\":%s}",
        d.warning ? "true" : "false", d.fixed_format_switch ? "true" : "false",
        d.other_warning ? "true" : "false", d.error ? "true" : "false",
        d.finite_data_replaced_by_infinity ? "true" : "false");
  }
  const auto& t = observation.presolve_stats.timings;
  std::fprintf(out, "],\"timings\":{\"read_seconds\":%.17g,\"presolve_seconds\":%.17g,\"canonicalize_seconds\":%.17g,\"kkt_setup_seconds\":%.17g,\"query_seconds\":%.17g,\"inspection_seconds\":%.17g,\"total_seconds\":%.17g}}\n",
      observation.read_seconds, t.preparation + t.presolve, observation.canonicalize_seconds,
      observation.kkt_setup_seconds, observation.query_seconds, observation.inspection_seconds, observation.total_seconds);
}

int run(std::vector<std::string> argv) {
  const auto total_start = Clock::now();
  Observation observation;
  Arguments args;
  solver::SolveResult result;
  result.backend = "ipm";
  result.backend_version = solver::ipm_version();
  try {
    if (argv.size() < 3 || argv[1] != "inspect")
      throw std::invalid_argument("用法：observe_aat_shared_structure inspect <模型.mps|模型.lp> <正式solver solve选项>");
    argv[1] = "solve";
    args = parse(argv);
    args.input = std::filesystem::absolute(args.input).lexically_normal();
    if (args.output) throw std::invalid_argument("观测器只向stdout写入一条JSON，不接受--output");
    const auto& options = args.options;
    if (options.backend != "ipm" || options.ipm.method != "homogeneous" ||
        options.ipm.linear_solver != "normal_cholmod_aat" || options.ipm.factor_reuse ||
        options.ipm.small_primal_schur || options.ipm.leaf_normal_elimination)
      throw std::invalid_argument("观测器要求原homogeneous+normal_cholmod_aat且关闭因子复用、小型Schur和叶消元");
    {
      const DiagnosticRedirect redirect;
      observation.stage = "read";
      const auto model = read_model(args, observation);
      result = presolve::make_shell(model);
      result = inspect_model(model, args, observation);
    }
  } catch (const solver::BudgetExpired&) {
    observation.status = "time_limit";
    observation.error = "只符号观测共享时间预算耗尽";
    result.status = result.backend_status = "time_limit";
  } catch (const presolve::Expired&) {
    observation.status = "time_limit";
    observation.error = "只符号观测共享时间预算耗尽";
    result.status = result.backend_status = "time_limit";
  } catch (const std::exception& error) {
    observation.status = "error"; observation.error = error.what();
    result.status = result.backend_status = "error";
  } catch (...) {
    observation.status = "error"; observation.error = "只符号观测出现未知异常";
    result.status = result.backend_status = "error";
  }
  result.read_seconds = observation.read_seconds;
  observation.total_seconds = seconds(total_start);
  result.total_seconds = observation.total_seconds;
  emit(args, result, observation);
  return observation.status == "complete" || observation.status == "early_not_inspected" ? 0 : 1;
}
}  // 命名空间 aat_shared_observer

#ifdef _WIN32
int wmain(int argc, wchar_t* argv[]) {
  std::vector<std::string> args;
  args.reserve(static_cast<std::size_t>(argc));
  for (int index = 0; index < argc; ++index) {
    const int length = WideCharToMultiByte(CP_UTF8, 0, argv[index], -1, nullptr, 0, nullptr, nullptr);
    if (length <= 0) return 2;
    std::string value(static_cast<std::size_t>(length), '\0');
    if (!WideCharToMultiByte(CP_UTF8, 0, argv[index], -1, value.data(), length, nullptr, nullptr)) return 2;
    value.resize(static_cast<std::size_t>(length - 1)); args.push_back(std::move(value));
  }
  return aat_shared_observer::run(std::move(args));
}
#else
int main(int argc, char* argv[]) { return aat_shared_observer::run({argv, argv + argc}); }
#endif
