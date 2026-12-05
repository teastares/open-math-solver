#pragma once

#include <array>
#include <bit>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <filesystem>
#include <fstream>
#include <span>
#include <string>
#include <string_view>
#include <vector>

namespace solver::detail::r211_capture {

inline thread_local int role = -1;

struct Role {
  int saved;
  explicit Role(int selected) noexcept : saved(role) { role = selected; }
  ~Role() { role = saved; }
  Role(const Role&) = delete;
  Role& operator=(const Role&) = delete;
};

inline int direction_role(const char* name) {
  if (!name) return -1;
  const std::string_view value(name);
  return value == "affine" ? 1 : value == "corrector" ? 2 : -1;
}

class Capture {
 public:
  void factored() noexcept {
    ++epoch_;
    roles_ = 0;
    written_ = false;
  }

  void accept(std::size_t nrow, std::size_t ncol, std::span<const std::int64_t> starts,
      std::span<const std::int64_t> rows, std::span<const double> matrix,
      std::span<const double> input, std::span<const double> solution) noexcept {
    if (written_ || failed_ || role < 0 || !target_epoch()) return;
    const char* dest = std::getenv("SOLVER_R211_CAPTURE_DIR");
    if (!dest || !*dest) return;
    if ((roles_ & (1U << role)) != 0) return;
    try {
      if (input.size() != nrow || solution.size() != nrow || starts.size() != ncol + 1 ||
          rows.size() != matrix.size()) throw std::invalid_argument("采集输入维数不一致");
      right_[static_cast<std::size_t>(role)].assign(input.begin(), input.end());
      answer_[static_cast<std::size_t>(role)].assign(solution.begin(), solution.end());
      roles_ |= 1U << role;
      if (roles_ != 7) return;
      const auto stem = std::string("factor-") + std::to_string(instance_) + "-epoch-" + std::to_string(epoch_);
      const auto base = std::filesystem::path(dest) / stem;
      const auto numeric_path = base.string() + ".bin";
      const auto reference_path = base.string() + ".ref";
      if (std::filesystem::exists(numeric_path) || std::filesystem::exists(reference_path))
        throw std::runtime_error("采集路径已存在");
      std::ofstream numeric(numeric_path, std::ios::binary);
      std::ofstream reference(reference_path, std::ios::binary);
      if (!numeric || !reference) throw std::runtime_error("采集输出无法打开");
      numeric.write("R211NUM1", 8);
      reference.write("R211REF1", 8);
      const std::array<std::uint64_t, 4> dimensions{nrow,ncol,rows.size(),epoch_};
      write(numeric, std::span<const std::uint64_t>(dimensions));
      write(reference, std::span<const std::uint64_t>(dimensions));
      write(numeric, starts);
      write(numeric, rows);
      write(numeric, matrix);
      for (const auto& value : right_) write(numeric, std::span<const double>(value));
      for (const auto& value : answer_) write(reference, std::span<const double>(value));
      numeric.close();
      reference.close();
      if (!numeric || !reference) throw std::runtime_error("采集输出未完整写入");
      written_ = true;
    } catch (const std::exception& error) {
      std::fprintf(stderr, "R211_CAPTURE_ERROR %s\n", error.what());
      failed_ = true;
    } catch (...) {
      std::fprintf(stderr, "R211_CAPTURE_ERROR\n");
      failed_ = true;
    }
  }

 private:
  template<class T>
  static void write(std::ofstream& stream, std::span<const T> data) {
    static_assert(sizeof(T) == 8 && std::endian::native == std::endian::little);
    stream.write(reinterpret_cast<const char*>(data.data()), static_cast<std::streamsize>(data.size_bytes()));
  }

  bool target_epoch() const noexcept { return epoch_ == 2 || epoch_ == 8 || epoch_ == 16; }

  inline static thread_local std::uint64_t next_instance_ = 0;
  const std::uint64_t instance_ = next_instance_++;
  std::uint64_t epoch_ = 0;
  unsigned roles_ = 0;
  bool written_ = false;
  bool failed_ = false;
  std::array<std::vector<double>,3> right_, answer_;
};

}  // namespace solver::detail::r211_capture
