// 在原位序和原算子上回放当前代的稀疏预条件器，真实残差决定是否整组三路回退。
#include "formal_replay.inc"

#include <memory>
#include <string>

namespace {

constexpr std::size_t max_corrections = 2;

struct Mask {
  std::vector<unsigned char> removed;
  std::uint64_t total_pairs = 0, removed_pairs = 0;
};

std::uint64_t pairs(Index degree) {
  return degree > 1 ? static_cast<std::uint64_t>(degree) * (degree - 1) / 2 : 0;
}

Mask make_mask(const Capture& original) {
  const auto primal_columns = original.header.ncol - original.header.nrow;
  Mask mask{std::vector<unsigned char>(primal_columns)};
  std::vector<long double> diagonal(original.header.nrow);
  for (std::size_t k = 0; k < original.values.size(); ++k) {
    const long double value = original.values[k];
    diagonal[original.rows[k]] += value * value;
  }
  require(std::all_of(diagonal.begin(), diagonal.end(), [](long double value) {
    return std::isfinite(value) && value > 0;
  }), "首代完整正则对角无法形成有限归一化值");
  struct Score { std::size_t column; std::uint64_t pair_count; long double score; };
  std::vector<Score> rated;
  for (std::size_t column = 0; column < primal_columns; ++column) {
    const auto begin = original.starts[column], end = original.starts[column + 1];
    const auto count = pairs(end - begin);
    if (!count) continue;
    long double norm = 0, burden = 0;
    for (auto k = begin; k < end; ++k) norm += std::abs(static_cast<long double>(original.values[k]));
    for (auto k = begin; k < end; ++k) {
      const auto value = std::abs(static_cast<long double>(original.values[k]));
      burden = std::max(burden, (value * norm) / diagonal[original.rows[k]]);
    }
    require(std::isfinite(burden) && burden >= 0, "首代列归一化负担无效");
    mask.total_pairs += count;
    rated.push_back({column, count, burden > 0 ? count / burden : std::numeric_limits<long double>::infinity()});
  }
  std::sort(rated.begin(), rated.end(), [](const Score& lhs, const Score& rhs) {
    return lhs.score == rhs.score ? lhs.column < rhs.column : lhs.score > rhs.score;
  });
  for (const auto& item : rated) {
    if (mask.removed_pairs >= (mask.total_pairs + 1) / 2) break;
    mask.removed[item.column] = 1;
    mask.removed_pairs += item.pair_count;
  }
  return mask;
}

class Preconditioner {
 public:
  Preconditioner(const Capture& original, const Mask& mask)
      : diagonal_(original.header.nrow) {
    reduced_.header = original.header;
    reduced_.starts.push_back(0);
    for (std::size_t column = 0; column < original.header.ncol; ++column) {
      const Index begin = original.starts[column], end = original.starts[column + 1];
      if (column < mask.removed.size() && mask.removed[column]) {
        removed_.emplace_back(begin, end);
        continue;
      }
      if (column >= mask.removed.size()) tail_start_ = std::min(tail_start_, retained_.size());
      for (auto k = begin; k < end; ++k) {
        retained_.push_back(k);
        reduced_.rows.push_back(original.rows[k]);
      }
      reduced_.starts.push_back(static_cast<Index>(retained_.size()));
    }
    require(tail_start_ != uninitialized && retained_.size() - tail_start_ == diagonal_.size(),
            "约化矩形尾部与正式正则对角不一致");
    reduced_.header.ncol = reduced_.starts.size() - 1;
    reduced_.header.nnz = retained_.size();
    reduced_.values.resize(retained_.size());
    normal_ = std::make_unique<NativeAat>(reduced_, solver_cholmod_aat_numeric);
  }

  bool refresh(const Capture& original) {
    std::fill(diagonal_.begin(), diagonal_.end(), 0);
    for (const auto& [begin, end] : removed_) {
      long double norm = 0;
      for (auto k = begin; k < end; ++k) norm += std::abs(static_cast<long double>(original.values[k]));
      for (auto k = begin; k < end; ++k)
        diagonal_[original.rows[k]] += norm * std::abs(static_cast<long double>(original.values[k]));
    }
    for (std::size_t j = 0; j < tail_start_; ++j) reduced_.values[j] = original.values[retained_[j]];
    for (std::size_t j = tail_start_; j < retained_.size(); ++j) {
      const double value = original.values[retained_[j]];
      const long double shift = diagonal_[reduced_.rows[j]];
      const long double current = value;
      const long double updated = shift > 0 ? std::sqrt(current * current + shift) : current;
      if (!std::isfinite(shift) || shift < 0 || !std::isfinite(updated) || updated <= 0 ||
          updated > std::numeric_limits<double>::max()) return false;
      reduced_.values[j] = static_cast<double>(updated);
    }
    return true;
  }

  NativeAat& normal() { return *normal_; }
  std::uint64_t columns() const { return reduced_.header.ncol; }
  std::uint64_t nonzeros() const { return reduced_.header.nnz; }

 private:
  static constexpr std::size_t uninitialized = std::numeric_limits<std::size_t>::max();
  std::size_t tail_start_ = uninitialized;
  std::vector<Index> retained_;
  std::vector<std::pair<Index, Index>> removed_;
  std::vector<long double> diagonal_;
  Capture reduced_;
  std::unique_ptr<NativeAat> normal_;
};

struct TrialRole {
  bool attempted = false, accepted = false;
  std::size_t corrections = 0, preconditioner_applies = 0, operator_applies = 0, checks = 0;
  std::int64_t solve_ns = 0, operator_ns = 0, check_ns = 0;
  const char* reason = "not_attempted";
  Error checked{.finite = false};
};

class CurrentOperator {
 public:
  explicit CurrentOperator(const Capture& capture)
      : capture_(capture), product_(capture.header.nrow), magnitude_(capture.header.nrow) {}

  void multiply(std::span<const double> x) { apply<false>(x); }
  const std::vector<long double>& product() const { return product_; }

  Error defect(std::span<const double> x, std::span<const double> rhs, std::span<double> correction_rhs) {
    apply<true>(x);
    Error result;
    for (std::size_t row = 0; row < rhs.size(); ++row) {
      const long double difference = static_cast<long double>(rhs[row]) - product_[row];
      const long double scale = magnitude_[row] + std::abs(static_cast<long double>(rhs[row]));
      if (!std::isfinite(difference) || !std::isfinite(scale) || (scale == 0 && difference != 0) ||
          std::abs(difference) > std::numeric_limits<double>::max()) return {.finite = false};
      correction_rhs[row] = static_cast<double>(difference);
      result.absolute = std::max(result.absolute, std::abs(difference));
      if (scale > 0)
        result.scaled_by_rectangular_majorant = std::max(result.scaled_by_rectangular_majorant,
                                                        std::abs(difference) / scale);
    }
    return result;
  }

 private:
  template<bool majorant>
  void apply(std::span<const double> x) {
    std::fill(product_.begin(), product_.end(), 0);
    if constexpr (majorant) std::fill(magnitude_.begin(), magnitude_.end(), 0);
    for (std::size_t col = 0; col < capture_.header.ncol; ++col) {
      long double dot = 0, absolute_dot = 0;
      for (auto k = capture_.starts[col]; k < capture_.starts[col + 1]; ++k) {
        const long double term = static_cast<long double>(capture_.values[k]) * x[capture_.rows[k]];
        dot += term;
        if constexpr (majorant) absolute_dot += std::abs(term);
      }
      for (auto k = capture_.starts[col]; k < capture_.starts[col + 1]; ++k) {
        const long double value = capture_.values[k];
        const Index row = capture_.rows[k];
        product_[row] += value * dot;
        if constexpr (majorant) magnitude_[row] += std::abs(value) * absolute_dot;
      }
    }
  }

  const Capture& capture_;
  std::vector<long double> product_, magnitude_;
};

bool narrow(long double value, double& out) {
  if (!std::isfinite(value) || std::abs(value) > std::numeric_limits<double>::max()) return false;
  out = static_cast<double>(value);
  return true;
}

bool trial_rhs(NativeAat& normal, CurrentOperator& current, std::span<const double> rhs,
               std::vector<double>& solution, int& status, TrialRole& role) {
  role.attempted = true;
  ++role.preconditioner_applies;
  role.reason = "initial_solve";
  if (!normal.solve(rhs, solution, status, role.solve_ns)) return false;
  std::vector<double> defect(rhs.size());
  std::vector<double> direction, preconditioned;
  long double previous = 0;
  for (std::size_t step = 0; step <= max_corrections; ++step) {
    const auto check_start = Clock::now();
    role.checked = current.defect(solution, rhs, defect);
    role.check_ns += since(check_start);
    ++role.checks;
    role.reason = "nonfinite_residual";
    if (!role.checked.finite) return false;
    if (role.checked.scaled_by_rectangular_majorant <= residual_limit) {
      role.reason = "accepted";
      role.accepted = true;
      return true;
    }
    role.reason = "correction_limit";
    if (step == max_corrections) return false;
    role.reason = "correction_solve";
    ++role.preconditioner_applies;
    if (!normal.solve(defect, preconditioned, status, role.solve_ns)) return false;
    long double rho = 0;
    for (std::size_t row = 0; row < rhs.size(); ++row)
      rho += static_cast<long double>(defect[row]) * preconditioned[row];
    role.reason = "invalid_cg_metric";
    if (!std::isfinite(rho) || rho <= 0) return false;
    if (!step) {
      direction.swap(preconditioned);
    } else {
      const long double beta = rho / previous;
      for (std::size_t row = 0; row < rhs.size(); ++row)
        if (!narrow(static_cast<long double>(preconditioned[row]) + beta * direction[row], direction[row]))
          return false;
    }
    const auto apply_start = Clock::now();
    current.multiply(direction);
    role.operator_ns += since(apply_start);
    ++role.operator_applies;
    long double curvature = 0;
    for (std::size_t row = 0; row < rhs.size(); ++row)
      curvature += static_cast<long double>(direction[row]) * current.product()[row];
    if (!std::isfinite(curvature) || curvature <= 0) return false;
    const long double alpha = rho / curvature;
    for (std::size_t row = 0; row < rhs.size(); ++row)
      if (!narrow(static_cast<long double>(solution[row]) + alpha * direction[row], solution[row])) return false;
    previous = rho;
    ++role.corrections;
  }
  return false;
}

std::array<Error, 3> check_final(const Capture& original, const Result& solved) {
  std::array<Error, 3> errors;
  for (std::size_t role = 0; role < roles.size(); ++role) {
    errors[role] = solved.solve_ok[role] ? residual(original, solved.answers[role], original.rhs[role]) : Error{.finite = false};
  }
  return errors;
}

struct Repeat {
  Result final, trial;
  std::array<TrialRole, 3> trial_roles;
  std::array<Error, 3> final_errors;
  std::array<std::size_t, 3> reference_changes{};
  std::int64_t refresh_ns = 0, final_check_ns = 0, total_ns = 0;
  bool used_trial = false, fallback = false, passed = false, attempted = false;
  const char* reason = "not_selected";
};

Repeat measure(const Capture& original, const Rhs& reference, NativeAat& full, Preconditioner* trial, bool exact_required) {
  const auto total_start = Clock::now();
  Repeat record;
  if (trial) {
    record.attempted = true;
    const auto refresh_start = Clock::now();
    const bool refreshed = trial->refresh(original);
    record.refresh_ns = since(refresh_start);
    record.reason = "refresh_nonfinite";
    if (refreshed) {
      auto& preconditioner = trial->normal();
      record.trial = preconditioner.factor();
      record.reason = "preconditioner_factor";
      if (record.trial.factor_ok) {
        CurrentOperator current(original);
        bool all_accepted = true;
        for (std::size_t j = 0; j < roles.size(); ++j) {
          auto& role = record.trial_roles[j];
          record.trial.solve_ok[j] = trial_rhs(preconditioner, current, original.rhs[j], record.trial.answers[j],
                                               record.trial.solve_status[j], role);
          record.trial.solve_ns[j] = role.solve_ns;
          if (!record.trial.solve_ok[j]) {
            all_accepted = false;
            record.reason = role.reason;
            break;
          }
        }
        if (all_accepted) {
          record.used_trial = true;
          record.reason = "accepted_all";
          record.final = std::move(record.trial);
          for (std::size_t j = 0; j < roles.size(); ++j) record.final_errors[j] = record.trial_roles[j].checked;
        }
      }
    }
    record.fallback = !record.used_trial;
  }
  if (!record.used_trial) {
    record.final = full.measure(original.rhs);
    const auto check_start = Clock::now();
    record.final_errors = check_final(original, record.final);
    record.final_check_ns = since(check_start);
  }
  record.passed = record.final.complete();
  for (std::size_t j = 0; j < roles.size(); ++j) {
    if (record.final.solve_ok[j]) record.reference_changes[j] = bit_changes(record.final.answers[j], reference[j]);
    const auto& error = record.final_errors[j];
    record.passed = record.passed && error.finite && error.scaled_by_rectangular_majorant <= residual_limit &&
                    (!(exact_required || !record.used_trial) || record.reference_changes[j] == 0);
  }
  record.total_ns = since(total_start);
  return record;
}

void write_error(std::ostream& stream, const Error& error) {
  stream << ",\"residual_finite\":" << error.finite
         << ",\"residual_pass\":" << (error.finite && error.scaled_by_rectangular_majorant <= residual_limit);
  if (error.finite)
    stream << ",\"max_absolute_residual\":" << error.absolute
           << ",\"max_rectangular_majorant_scaled_residual\":" << error.scaled_by_rectangular_majorant;
}

void write_repeat(std::ostream& stream, const Repeat& row, std::size_t index) {
  const auto& trial_factor = row.used_trial ? row.final : row.trial;
  const auto& result = row.final;
  stream << "{\"repetition\":" << index << ",\"total_ns\":" << row.total_ns << ",\"refresh_ns\":" << row.refresh_ns
         << ",\"trial_factor_ns\":" << trial_factor.factor_ns
         << ",\"trial_factor_check_ns\":" << trial_factor.factor_check_ns
         << ",\"trial_factor_status\":" << trial_factor.factor_status
         << ",\"trial_factor_ok\":" << trial_factor.factor_ok
         << ",\"final_check_ns\":" << row.final_check_ns << ",\"attempted\":" << row.attempted
         << ",\"trial_accepted\":" << row.used_trial << ",\"fallback\":" << row.fallback
         << ",\"failure_reason\":\"" << row.reason << "\",\"trial_roles\":[";
  for (std::size_t j = 0; j < roles.size(); ++j) {
    if (j) stream << ',';
    const auto& role = row.trial_roles[j];
    stream << "{\"role\":\"" << roles[j] << "\",\"attempted\":" << role.attempted << ",\"accepted\":" << role.accepted
           << ",\"corrections\":" << role.corrections << ",\"preconditioner_applies\":" << role.preconditioner_applies
           << ",\"operator_applies\":" << role.operator_applies << ",\"checks\":" << role.checks
           << ",\"solve_ns\":" << role.solve_ns << ",\"operator_ns\":" << role.operator_ns << ",\"check_ns\":" << role.check_ns
           << ",\"reason\":\"" << role.reason << '"';
    write_error(stream, role.checked);
    stream << '}';
  }
  stream << "],\"solution\":{\"factor_ns\":" << result.factor_ns << ",\"factor_check_ns\":" << result.factor_check_ns
         << ",\"factor_status\":" << result.factor_status << ",\"factor_return\":" << result.factor_return
         << ",\"minor\":" << result.minor << ",\"factor_ok\":" << result.factor_ok
         << ",\"blas_ok\":" << result.blas_ok << ",\"solves\":[";
  for (std::size_t j = 0; j < roles.size(); ++j) {
    if (j) stream << ',';
    stream << "{\"role\":\"" << roles[j] << "\",\"ns\":" << result.solve_ns[j] << ",\"ok\":" << result.solve_ok[j]
           << ",\"status\":" << result.solve_status[j];
    write_error(stream, row.final_errors[j]);
    stream << '}';
  }
  stream << "],\"residuals_pass\":" << (result.complete() && std::all_of(row.final_errors.begin(), row.final_errors.end(),
      [](const Error& error) { return error.finite && error.scaled_by_rectangular_majorant <= residual_limit; }))
         << "},\"reference_bit_changes\":[";
  for (std::size_t j = 0; j < roles.size(); ++j) {
    if (j) stream << ',';
    if (result.solve_ok[j]) stream << row.reference_changes[j];
    else stream << "null";
  }
  stream << "],\"passed\":" << row.passed << '}';
}

std::vector<std::pair<std::string, std::string>> jobs(const char* list) {
  std::ifstream stream(list, std::ios::binary);
  require(stream.is_open(), "无法打开模型首代和后续矩形清单");
  std::vector<std::pair<std::string, std::string>> result;
  for (std::string line; std::getline(stream, line);) {
    if (line.ends_with('\r')) line.pop_back();
    const auto sep = line.find('\t');
    require(sep != std::string::npos && sep > 0 && sep + 1 < line.size() && line.find('\t', sep + 1) == std::string::npos,
            "每行须为矩形路径和参考路径，以一个制表符分隔");
    result.emplace_back(line.substr(0, sep), line.substr(sep + 1));
  }
  require(stream.eof() && !stream.bad() && !result.empty(), "缺少模型真实矩形清单");
  return result;
}

struct Preparation {
  Mask mask;
  std::unique_ptr<NativeAat> full;
  std::unique_ptr<Preconditioner> trial;
  std::int64_t total = 0, mask_ns = 0, full_ns = 0, trial_ns = 0;
  const char* status = "stock";
};

Preparation prepare(const Capture& first, bool candidate) {
  const auto start = Clock::now();
  Preparation result;
  result.full = std::make_unique<NativeAat>(first, solver_cholmod_aat_numeric);
  result.full_ns = since(start);
  if (candidate) {
    result.status = "mask_failed";
    const auto mask_start = Clock::now();
    try {
      result.mask = make_mask(first);
      result.status = "no_pairs";
    } catch (const std::exception&) {
      // 预筛的资源或数值异常保留常规分支。
    }
    result.mask_ns = since(mask_start);
    if (result.mask.removed_pairs) {
      result.status = "trial_symbolic_failed";
      const auto trial_start = Clock::now();
      try {
        result.trial = std::make_unique<Preconditioner>(first, result.mask);
        const auto& reduced = result.trial->normal();
        const auto& full = *result.full;
        result.status = (reduced.symbolic_fl < full.symbolic_fl && reduced.symbolic_lnz < full.symbolic_lnz &&
                         reduced.factor_slots() < full.factor_slots()) ? "ready" : "symbolic_rejected";
      } catch (const std::exception&) {
        // 已经计入尝试过的符号准备，后续各代按完整分解求解。
      }
      result.trial_ns = since(trial_start);
    }
  }
  result.total = since(start);
  return result;
}

void write_prepare(std::ostream& stream, const Preparation& prepared, std::uint64_t seed_epoch) {
  stream << "{\"status\":\"" << prepared.status << "\",\"seed_epoch\":" << seed_epoch
         << ",\"total_ns\":" << prepared.total << ",\"mask_ns\":" << prepared.mask_ns
         << ",\"full_prepare_ns\":" << prepared.full_ns << ",\"trial_prepare_ns\":" << prepared.trial_ns
         << ",\"total_pairs\":" << prepared.mask.total_pairs << ",\"removed_pairs\":" << prepared.mask.removed_pairs
         << ",\"full_fl\":" << prepared.full->symbolic_fl << ",\"full_lnz\":" << prepared.full->symbolic_lnz
         << ",\"full_xsize\":" << prepared.full->factor_slots() << ",\"full_supernodes\":" << prepared.full->supernodes();
  if (prepared.trial) {
    auto& trial = prepared.trial->normal();
    stream << ",\"trial_fl\":" << trial.symbolic_fl << ",\"trial_lnz\":" << trial.symbolic_lnz
           << ",\"trial_xsize\":" << trial.factor_slots() << ",\"trial_ncol\":" << prepared.trial->columns()
           << ",\"trial_nnz\":" << prepared.trial->nonzeros();
  }
  stream << ",\"removed_columns\":[";
  bool seen = false;
  for (std::size_t column = 0; column < prepared.mask.removed.size(); ++column) {
    if (!prepared.mask.removed[column]) continue;
    if (seen) stream << ',';
    stream << column;
    seen = true;
  }
  stream << "]}";
}

}  // 匿名命名空间

int main(int argc, char** argv) {
  try {
    static_assert(sizeof(double) == 8 && std::numeric_limits<double>::is_iec559);
    static_assert(std::numeric_limits<long double>::digits > std::numeric_limits<double>::digits);
    require(std::endian::native == std::endian::little && argc == 5,
            "用法：replay JOBS.tsv REPORT.json stock|candidate REPEATS");
    const std::string_view arm = argv[3], repeats_text = argv[4];
    require(arm == "stock" || arm == "candidate", "只允许已锁定正式或候选分支");
    require(repeats_text == "1" || repeats_text == "5", "资格只跑一次，全量必须五次");
    const std::size_t repeats = repeats_text == "5" ? 5 : 1;
    require(!std::filesystem::exists(argv[2]) && std::getenv("OPENBLAS_CORETYPE") == nullptr,
            "回放报告已存在或覆盖了正式 OpenBLAS 派发");
    openblas_set_num_threads(1);
    const char* core = openblas_get_corename();
    const int threads = openblas_get_num_threads(), parallel = openblas_get_parallel();
    require(core && std::string_view(core) == "Cooperlake" && threads == 1 && parallel == 0,
            "实际 OpenBLAS 未使用正式单线程运行时");
    const auto inputs = jobs(argv[1]);
    const auto first = read_capture(inputs.front().first.c_str());
    const bool candidate = arm == "candidate";
    auto prepared = prepare(first, candidate);
    auto* trial = std::string_view(prepared.status) == "ready" ? prepared.trial.get() : nullptr;
    std::ofstream report(argv[2], std::ios::binary);
    require(report.is_open(), "无法创建原生报告");
    report << std::boolalpha << std::setprecision(std::numeric_limits<long double>::max_digits10)
           << "{\"round\":234,\"schema\":1,\"arm\":\"" << arm << "\",\"repeats\":" << repeats
           << ",\"core\":\"" << core << "\",\"threads\":" << threads << ",\"parallel\":" << parallel
           << ",\"residual_limit\":" << residual_limit << ",\"max_corrections\":" << max_corrections << ",\"prepare\":";
    write_prepare(report, prepared, first.header.epoch);
    report << ",\"epochs\":[";
    std::uint64_t previous_epoch = 0;
    bool passed = true;
    for (std::size_t j = 0; j < inputs.size(); ++j) {
      const Capture following = j ? read_capture(inputs[j].first.c_str()) : Capture{};
      const auto& original = j ? following : first;
      require(original.header.epoch > previous_epoch && original.header.nrow == first.header.nrow &&
              original.header.ncol == first.header.ncol && original.starts == first.starts && original.rows == first.rows,
              "模型后续世代不在首代固定结构和顺序内");
      previous_epoch = original.header.epoch;
      const auto reference = read_reference(inputs[j].second.c_str(), original.header);
      prepared.full->bind_values(original.values);
      if (j) report << ',';
      report << "{\"epoch\":" << original.header.epoch << ",\"nrow\":" << original.header.nrow
             << ",\"ncol\":" << original.header.ncol << ",\"nnz\":" << original.header.nnz << ",\"repetitions\":[";
      for (std::size_t i = 0; i < repeats; ++i) {
        const auto result = measure(original, reference, *prepared.full, trial, !candidate);
        if (i) report << ',';
        write_repeat(report, result, i);
        passed = passed && result.passed;
      }
      report << "]}";
    }
    report << "],\"passed\":" << passed << "}\n";
    require(report.good(), "原生报告写入失败");
    return passed ? 0 : 2;
  } catch (const std::exception& error) {
    std::cerr << error.what() << '\n';
    return 1;
  }
}
