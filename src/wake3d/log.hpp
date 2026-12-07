/**
 * \file   log.hpp
 * \brief  Rank-aware console output and the driver's error type.
 */
#pragma once

#include <stdexcept>
#include <string>

namespace wake3d {

/** A driver error. A collective error is detected on every rank, so only the
 *  root rank prints it; any other error is printed by the rank that raised it. */
class Error : public std::runtime_error {
 public:
  explicit Error(const std::string& what, bool collective = false)
      : std::runtime_error(what), collective_(collective) {}
  bool collective() const noexcept { return collective_; }

 private:
  bool collective_;
};

namespace log {

/** Sets the world rank used to decide who prints; call once after MPI_Init. */
void set_rank(int world_rank) noexcept;
int rank() noexcept;
bool is_root() noexcept;

/** Root-only messages. */
[[gnu::format(printf, 1, 2)]] void info(const char* fmt, ...);
[[gnu::format(printf, 1, 2)]] void warn(const char* fmt, ...);
/** Any rank: prefixed with the rank number. */
[[gnu::format(printf, 1, 2)]] void rank_warn(const char* fmt, ...);
[[gnu::format(printf, 1, 2)]] void rank_error(const char* fmt, ...);
/** Any rank, no prefix (e.g. a group master's timing line). */
[[gnu::format(printf, 1, 2)]] void print(const char* fmt, ...);

/** printf into a std::string. */
[[gnu::format(printf, 1, 2)]] std::string format(const char* fmt, ...);

void line_break();      ///<  ------------
void line_break_set();  ///< +============+

}  // namespace log
}  // namespace wake3d
