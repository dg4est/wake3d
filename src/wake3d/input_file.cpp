#include "wake3d/input_file.hpp"

#include <cerrno>
#include <cstdint>
#include <cstdlib>
#include <fstream>
#include <sstream>

#include "wake3d/log.hpp"

namespace wake3d {
namespace {

std::string_view trim(std::string_view s) {
  const auto first = s.find_first_not_of(" \t\r\n");
  if (first == std::string_view::npos) return {};
  const auto last = s.find_last_not_of(" \t\r\n");
  return s.substr(first, last - first + 1);
}

bool parse_int(const std::string& tok, int& out) {
  errno = 0;
  char* end = nullptr;
  const long v = std::strtol(tok.c_str(), &end, 10);
  if (errno != 0 || end == tok.c_str() || *end != '\0') return false;
  if (v < INT32_MIN || v > INT32_MAX) return false;
  out = static_cast<int>(v);
  return true;
}

bool parse_double(const std::string& tok, double& out) {
  errno = 0;
  char* end = nullptr;
  const double v = std::strtod(tok.c_str(), &end);
  if (errno != 0 || end == tok.c_str() || *end != '\0') return false;
  out = v;
  return true;
}

}  // namespace

InputFile InputFile::parse(std::string_view text, std::string name) {
  InputFile f;
  f.name_ = std::move(name);
  int lineno = 0;
  std::size_t pos = 0;
  while (pos <= text.size()) {
    const auto eol = text.find('\n', pos);
    std::string_view line = text.substr(pos, eol == std::string_view::npos ? text.npos : eol - pos);
    pos = (eol == std::string_view::npos) ? text.size() + 1 : eol + 1;
    ++lineno;

    if (const auto hash = line.find('#'); hash != std::string_view::npos) line = line.substr(0, hash);
    const auto colon = line.find(':');
    if (colon == std::string_view::npos) continue;
    const std::string_view key = trim(line.substr(0, colon));
    if (key.empty() || key.find_first_of(" \t") != std::string_view::npos) continue;
    const std::string_view value = trim(line.substr(colon + 1));

    if (f.entries_.find(key) != f.entries_.end()) {
      f.duplicates_.emplace_back(std::string(key), lineno);
      continue;
    }
    f.entries_.emplace(std::string(key), Entry{std::string(value), lineno, false});
  }
  return f;
}

InputFile InputFile::read_collective(const std::filesystem::path& path, const mpi::Comm& comm) {
  std::string text;
  int ok = 1;
  if (comm.is_root()) {
    std::ifstream in(path);
    if (!in) {
      ok = 0;
    } else {
      std::ostringstream ss;
      ss << in.rdbuf();
      text = ss.str();
    }
  }
  comm.bcast(ok);
  if (!ok) {
    throw Error("cannot read input file " + path.string() + "\n         Usage: wake3d.mpi <input file>",
                true);
  }
  comm.bcast(text);
  return parse(text, path.string());
}

const InputFile::Entry* InputFile::find(std::string_view key) const {
  const auto it = entries_.find(key);
  if (it == entries_.end()) return nullptr;
  it->second.used = true;
  return &it->second;
}

bool InputFile::has(std::string_view key) const { return entries_.find(key) != entries_.end(); }

std::vector<std::string> InputFile::tokens(std::string_view key) const {
  const Entry* e = find(key);
  std::vector<std::string> out;
  if (!e) return out;
  std::string v = e->value;
  for (char& c : v)
    if (c == ',') c = ' ';
  std::istringstream ss(v);
  for (std::string t; ss >> t;) out.push_back(t);
  return out;
}

std::optional<std::string> InputFile::get_string(std::string_view key) const {
  const Entry* e = find(key);
  if (!e) return std::nullopt;
  return e->value;
}

std::optional<int> InputFile::get_int(std::string_view key) const {
  auto v = get_ints(key, 1);
  if (!v) return std::nullopt;
  return (*v)[0];
}

std::optional<double> InputFile::get_double(std::string_view key) const {
  auto v = get_doubles(key, 1);
  if (!v) return std::nullopt;
  return (*v)[0];
}

std::optional<std::vector<int>> InputFile::get_ints(std::string_view key, std::size_t n) const {
  if (!has(key)) return std::nullopt;
  const auto toks = tokens(key);
  std::vector<int> out(n);
  for (std::size_t i = 0; i < n; ++i) {
    if (i >= toks.size() || !parse_int(toks[i], out[i])) {
      throw Error(log::format("%s line %d: '%.*s:' needs %zu integer value(s)", name_.c_str(),
                              entries_.find(key)->second.line, static_cast<int>(key.size()),
                              key.data(), n),
                  true);
    }
  }
  return out;
}

std::optional<std::vector<double>> InputFile::get_doubles(std::string_view key, std::size_t n) const {
  if (!has(key)) return std::nullopt;
  const auto toks = tokens(key);
  std::vector<double> out(n);
  for (std::size_t i = 0; i < n; ++i) {
    if (i >= toks.size() || !parse_double(toks[i], out[i])) {
      throw Error(log::format("%s line %d: '%.*s:' needs %zu number(s)", name_.c_str(),
                              entries_.find(key)->second.line, static_cast<int>(key.size()),
                              key.data(), n),
                  true);
    }
  }
  return out;
}

int InputFile::require_int(std::string_view key) const {
  auto v = get_int(key);
  if (!v) {
    throw Error(log::format("mandatory keyword '%.*s:' not found in %s", static_cast<int>(key.size()),
                            key.data(), name_.c_str()),
                true);
  }
  return *v;
}

std::string InputFile::require_string(std::string_view key) const {
  auto v = get_string(key);
  if (!v || v->empty()) {
    throw Error(log::format("mandatory keyword '%.*s:' not found in %s", static_cast<int>(key.size()),
                            key.data(), name_.c_str()),
                true);
  }
  return *v;
}

std::vector<std::pair<std::string, int>> InputFile::unused_keys() const {
  std::vector<std::pair<std::string, int>> out;
  for (const auto& [k, e] : entries_)
    if (!e.used) out.emplace_back(k, e.line);
  return out;
}

}  // namespace wake3d
