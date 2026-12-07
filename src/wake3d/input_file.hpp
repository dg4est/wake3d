/**
 * \file   input_file.hpp
 * \brief  The input.wake3d format: one "key: value" per line.
 *
 * Text after '#' is a comment. A line whose text before the first ':' is not a
 * single word (no spaces) is ignored, so banners and free text are allowed. If
 * a key appears twice, the first one wins (as in the original driver) and a
 * warning is given. Values may be separated by spaces or commas.
 *
 * Every lookup marks its key as used, so keys nobody asked for (typos such as
 * "retart_counter") can be reported.
 */
#pragma once

#include <filesystem>
#include <map>
#include <optional>
#include <string>
#include <string_view>
#include <vector>

#include "wake3d/mpi.hpp"

namespace wake3d {

class InputFile {
 public:
  InputFile() = default;

  /** Parses text; \p name is used in messages. */
  static InputFile parse(std::string_view text, std::string name);
  /** Reads the file on the root rank and broadcasts it: one file read per run. */
  static InputFile read_collective(const std::filesystem::path& path, const mpi::Comm& comm);

  bool has(std::string_view key) const;

  std::optional<std::string> get_string(std::string_view key) const;
  std::optional<int> get_int(std::string_view key) const;
  std::optional<double> get_double(std::string_view key) const;
  /** The first \p n values; std::nullopt if the key is missing. Throws if the
   *  key is present with fewer than \p n numbers. */
  std::optional<std::vector<int>> get_ints(std::string_view key, std::size_t n) const;
  std::optional<std::vector<double>> get_doubles(std::string_view key, std::size_t n) const;

  /** Convenience: value or default. */
  int get_int_or(std::string_view key, int fallback) const { return get_int(key).value_or(fallback); }
  /** Required variants throw a collective wake3d::Error when the key is missing. */
  int require_int(std::string_view key) const;
  std::string require_string(std::string_view key) const;

  /** Keys present in the file that nobody looked up, with their line numbers. */
  std::vector<std::pair<std::string, int>> unused_keys() const;
  /** Keys that appeared more than once, with the line of the ignored copy. */
  const std::vector<std::pair<std::string, int>>& duplicate_keys() const { return duplicates_; }

  const std::string& name() const { return name_; }

 private:
  struct Entry {
    std::string value;
    int line = 0;
    mutable bool used = false;
  };
  const Entry* find(std::string_view key) const;
  std::vector<std::string> tokens(std::string_view key) const;

  std::string name_;
  std::map<std::string, Entry, std::less<>> entries_;
  std::vector<std::pair<std::string, int>> duplicates_;
};

}  // namespace wake3d
