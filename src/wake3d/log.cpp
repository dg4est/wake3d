#include "wake3d/log.hpp"

#include <cstdarg>
#include <cstdio>
#include <vector>

namespace wake3d::log {
namespace {

int g_rank = 0;

constexpr const char* kReset = "\x1B[0m";
constexpr const char* kRed = "\x1B[1;31m";
constexpr const char* kYellow = "\x1B[1;33m";

std::string vformat(const char* fmt, std::va_list args) {
  std::va_list copy;
  va_copy(copy, args);
  const int n = std::vsnprintf(nullptr, 0, fmt, copy);
  va_end(copy);
  if (n <= 0) return {};
  std::vector<char> buf(static_cast<std::size_t>(n) + 1);
  std::vsnprintf(buf.data(), buf.size(), fmt, args);
  return std::string(buf.data(), static_cast<std::size_t>(n));
}

void emit(std::FILE* stream, const char* color, const std::string& prefix, const std::string& msg) {
  if (color) {
    std::fprintf(stream, "%s%s%s%s\n", color, prefix.c_str(), msg.c_str(), kReset);
  } else {
    std::fprintf(stream, "%s%s\n", prefix.c_str(), msg.c_str());
  }
  std::fflush(stream);
}

}  // namespace

void set_rank(int world_rank) noexcept { g_rank = world_rank; }
int rank() noexcept { return g_rank; }
bool is_root() noexcept { return g_rank == 0; }

std::string format(const char* fmt, ...) {
  std::va_list args;
  va_start(args, fmt);
  std::string s = vformat(fmt, args);
  va_end(args);
  return s;
}

void info(const char* fmt, ...) {
  if (!is_root()) return;
  std::va_list args;
  va_start(args, fmt);
  emit(stdout, nullptr, "", vformat(fmt, args));
  va_end(args);
}

void warn(const char* fmt, ...) {
  if (!is_root()) return;
  std::va_list args;
  va_start(args, fmt);
  emit(stdout, kYellow, "[wake3d] Warning: ", vformat(fmt, args));
  va_end(args);
}

void rank_warn(const char* fmt, ...) {
  std::va_list args;
  va_start(args, fmt);
  emit(stdout, kYellow, format("[wake3d] Warning rank %d: ", g_rank), vformat(fmt, args));
  va_end(args);
}

void rank_error(const char* fmt, ...) {
  std::va_list args;
  va_start(args, fmt);
  emit(stderr, kRed, format("[wake3d] ERROR rank %d: ", g_rank), vformat(fmt, args));
  va_end(args);
}

void print(const char* fmt, ...) {
  std::va_list args;
  va_start(args, fmt);
  emit(stdout, nullptr, "", vformat(fmt, args));
  va_end(args);
}

void line_break() { info(" %s ", std::string(60, '-').c_str()); }
void line_break_set() { info("+%s+", std::string(60, '=').c_str()); }

}  // namespace wake3d::log
