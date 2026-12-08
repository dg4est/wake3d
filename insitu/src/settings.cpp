#include "settings.hpp"

#include <algorithm>
#include <cerrno>
#include <cmath>
#include <cstdlib>
#include <functional>
#include <map>
#include <set>

namespace wake3d::insitu {
namespace {

std::string trim(std::string_view s) {
  const auto b = s.find_first_not_of(" \t\r");
  if (b == std::string_view::npos) return {};
  const auto e = s.find_last_not_of(" \t\r");
  return std::string(s.substr(b, e - b + 1));
}

std::vector<std::string> split_values(std::string_view s) {
  std::vector<std::string> out;
  std::string cur;
  for (char c : s) {
    if (c == ' ' || c == '\t' || c == ',' || c == '\r') {
      if (!cur.empty()) out.push_back(std::move(cur)), cur.clear();
    } else {
      cur.push_back(c);
    }
  }
  if (!cur.empty()) out.push_back(std::move(cur));
  return out;
}

std::string lower(std::string s) {
  std::transform(s.begin(), s.end(), s.begin(), [](unsigned char c) { return static_cast<char>(std::tolower(c)); });
  return s;
}

const std::map<std::string, GeometryType>& geometry_types() {
  static const std::map<std::string, GeometryType> m = {
      {"volume", GeometryType::Volume},       {"plane", GeometryType::Plane},
      {"isosurface", GeometryType::Isosurface}, {"threshold", GeometryType::Threshold},
      {"box", GeometryType::Box},             {"sphere", GeometryType::Sphere},
      {"actions", GeometryType::Actions}};
  return m;
}

/** One "key: value" line. */
struct Entry {
  int line;
  std::string key;
  std::vector<std::string> values;
};

class Parser {
 public:
  Parser(int dim, int nfield, ParseResult& r) : dim_(dim), nfield_(nfield), r_(r) {}

  void error(const Entry& e, const std::string& what) {
    r_.errors.push_back("line " + std::to_string(e.line) + ": " + e.key + ": " + what);
  }

  bool count(const Entry& e, std::size_t lo, std::size_t hi) {
    if (e.values.size() >= lo && e.values.size() <= hi) return true;
    if (lo == hi) {
      error(e, "expected " + std::to_string(lo) + " value(s), found " + std::to_string(e.values.size()));
    } else {
      error(e, "expected " + std::to_string(lo) + " to " + std::to_string(hi) + " values, found " +
                   std::to_string(e.values.size()));
    }
    return false;
  }

  std::optional<double> real(const Entry& e, const std::string& s) {
    errno = 0;
    char* end = nullptr;
    const double v = std::strtod(s.c_str(), &end);
    if (end == s.c_str() || *end != '\0' || errno == ERANGE || !std::isfinite(v)) {
      error(e, "'" + s + "' is not a number");
      return std::nullopt;
    }
    return v;
  }

  std::optional<int> integer(const Entry& e, const std::string& s) {
    errno = 0;
    char* end = nullptr;
    const long v = std::strtol(s.c_str(), &end, 10);
    if (end == s.c_str() || *end != '\0' || errno == ERANGE || v < INT_MIN || v > INT_MAX) {
      error(e, "'" + s + "' is not an integer");
      return std::nullopt;
    }
    return static_cast<int>(v);
  }

  template <class T, std::size_t N>
  void reals(const Entry& e, std::array<T, N>& out, std::size_t n) {
    if (!count(e, n, n)) return;
    for (std::size_t i = 0; i < n; ++i) {
      if (auto v = real(e, e.values[i])) out[i] = static_cast<T>(*v);
    }
  }

  void variable_list(const Entry& e, std::vector<std::string>& out) {
    if (!count(e, 1, 64)) return;
    out.clear();
    for (const auto& v : e.values) {
      if (!is_known_variable(v, nfield_)) {
        error(e, "unknown variable '" + v + "'" + known_list());
      } else if (std::find(out.begin(), out.end(), v) == out.end()) {
        out.push_back(v);
      }
    }
  }

  std::string known_list() const {
    std::string s = " (density, momentum, energy, velocity, pressure, mach, iblank, group, rank, vorticity, qcriterion, field0";
    if (nfield_ > 1) s += "..field" + std::to_string(nfield_ - 1);
    return s + ")";
  }

  void global(const Entry& e, Settings& s) {
    if (e.key == "output_directory") {
      if (count(e, 1, 1)) s.output_directory = e.values[0];
    } else if (e.key == "gamma") {
      if (count(e, 1, 1)) {
        if (auto v = real(e, e.values[0])) {
          if (*v <= 1.0) error(e, "must be greater than 1");
          else s.gamma = *v;
        }
      }
    } else if (e.key == "blanking") {
      if (!count(e, 1, 1)) return;
      const auto v = lower(e.values[0]);
      if (v == "none") s.blanking = Blanking::None;
      else if (v == "hole") s.blanking = Blanking::Hole;
      else if (v == "hole_fringe") s.blanking = Blanking::HoleFringe;
      else error(e, "expected none, hole or hole_fringe");
    } else if (e.key == "high_order_refinement") {
      if (!count(e, 1, 1)) return;
      if (auto v = integer(e, e.values[0])) {
        if (*v < 0 || *v > 16) error(e, "expected 0 (the polynomial degree) to 16");
        else s.high_order_refinement = *v;
      }
    } else if (e.key == "variables") {
      variable_list(e, s.variables);
    } else {
      error(e, "unknown key (before the first \"geometry:\")");
    }
  }

  void geometry(const Entry& e, Geometry& g) {
    const auto t = g.type;
    auto only = [&](std::initializer_list<GeometryType> types) {
      if (std::find(types.begin(), types.end(), t) != types.end()) return true;
      error(e, std::string("not a key of a ") + geometry_name(t) + " geometry");
      return false;
    };
    if (e.key == "label") {
      if (!count(e, 1, 1)) return;
      const auto& v = e.values[0];
      const bool ok = std::all_of(v.begin(), v.end(), [](unsigned char c) {
        return std::isalnum(c) || c == '_' || c == '-';
      });
      if (!ok) error(e, "use letters, digits, '_' and '-' only (it names the output files)");
      else g.label = v;
    } else if (e.key == "frequency") {
      if (!count(e, 1, 1)) return;
      if (auto v = integer(e, e.values[0])) {
        if (*v < -1) error(e, "expected N > 0 (every N steps), -1 (last step) or 0 (off)");
        else g.frequency = *v;
      }
    } else if (e.key == "start_step" || e.key == "end_step") {
      if (!count(e, 1, 1)) return;
      if (auto v = integer(e, e.values[0])) (e.key == "start_step" ? g.start_step : g.end_step) = *v;
    } else if (e.key == "file") {
      if (only({GeometryType::Actions}) && count(e, 1, 1)) g.file = e.values[0];
    } else if (e.key == "variables") {
      variable_list(e, g.variables);
    } else if (e.key == "output") {
      if (!count(e, 1, 2)) return;
      g.extract = g.image = false;
      for (const auto& v0 : e.values) {
        const auto v = lower(v0);
        if (v == "extract") g.extract = true;
        else if (v == "image") g.image = true;
        else error(e, "expected extract and/or image");
      }
    } else if (e.key == "image_variable") {
      if (!count(e, 1, 1)) return;
      if (!is_known_variable(e.values[0], nfield_)) error(e, "unknown variable '" + e.values[0] + "'");
      else if (is_vector_variable(e.values[0])) error(e, "must be a scalar variable");
      else g.image_variable = e.values[0];
    } else if (e.key == "image_size") {
      if (!count(e, 2, 2)) return;
      for (int i = 0; i < 2; ++i) {
        if (auto v = integer(e, e.values[i])) {
          if (*v < 16 || *v > 16384) error(e, "expected 16 to 16384 pixels");
          else g.image_size[i] = *v;
        }
      }
    } else if (e.key == "color_range") {
      std::array<double, 2> c{};
      reals(e, c, 2);
      g.color_range = c;
    } else if (e.key == "camera_position" || e.key == "camera_look_at" || e.key == "camera_up") {
      std::array<double, 3> v{};
      reals(e, v, 3);
      (e.key == "camera_position" ? g.camera.position : e.key == "camera_look_at" ? g.camera.look_at : g.camera.up) = v;
    } else if (e.key == "camera_zoom") {
      if (count(e, 1, 1)) {
        if (auto v = real(e, e.values[0])) g.camera.zoom = *v;
      }
    } else if (e.key == "center") {
      if (only({GeometryType::Plane, GeometryType::Sphere})) reals(e, g.center, static_cast<std::size_t>(dim_));
    } else if (e.key == "normal") {
      if (only({GeometryType::Plane})) reals(e, g.normal, 3);
    } else if (e.key == "lo" || e.key == "hi") {
      if (only({GeometryType::Box})) reals(e, e.key == "lo" ? g.lo : g.hi, static_cast<std::size_t>(dim_));
    } else if (e.key == "radius") {
      if (!only({GeometryType::Sphere}) || !count(e, 1, 1)) return;
      if (auto v = real(e, e.values[0])) {
        if (*v <= 0.0) error(e, "must be positive");
        else g.radius = *v;
      }
    } else if (e.key == "keep") {
      if (!only({GeometryType::Box, GeometryType::Sphere}) || !count(e, 1, 1)) return;
      const auto v = lower(e.values[0]);
      if (v == "inside") g.keep_inside = true;
      else if (v == "outside") g.keep_inside = false;
      else error(e, "expected inside or outside");
    } else if (e.key == "variable") {
      if (!only({GeometryType::Isosurface, GeometryType::Threshold}) || !count(e, 1, 1)) return;
      if (!is_known_variable(e.values[0], nfield_)) error(e, "unknown variable '" + e.values[0] + "'");
      else if (is_vector_variable(e.values[0])) error(e, "must be a scalar variable");
      else g.variable = e.values[0];
    } else if (e.key == "values") {
      if (!only({GeometryType::Isosurface}) || !count(e, 1, 64)) return;
      g.values.clear();
      for (const auto& s : e.values) {
        if (auto v = real(e, s)) g.values.push_back(*v);
      }
    } else if (e.key == "range") {
      if (!only({GeometryType::Threshold}) || !count(e, 2, 2)) return;
      g.values.clear();
      for (const auto& s : e.values) {
        if (auto v = real(e, s)) g.values.push_back(*v);
      }
    } else {
      error(e, std::string("unknown key of a ") + geometry_name(t) + " geometry");
    }
  }

  /** Checks a finished geometry: required keys, defaults. */
  void finish(Geometry& g, const Settings& s, const std::set<std::string>& keys, int index) {
    auto missing = [&](const char* k) {
      if (keys.count(k)) return false;
      r_.errors.push_back("line " + std::to_string(g.line) + ": geometry " + geometry_name(g.type) + " needs \"" + k +
                          ":\"");
      return true;
    };
    if (g.label.empty()) g.label = std::string(geometry_name(g.type)) + std::to_string(index);
    switch (g.type) {
      case GeometryType::Plane:
        if (dim_ != 3) {
          r_.errors.push_back("line " + std::to_string(g.line) + ": plane geometries need a 3D mesh");
          return;
        }
        missing("center");
        if (!missing("normal") && g.normal[0] == 0.0 && g.normal[1] == 0.0 && g.normal[2] == 0.0) {
          r_.errors.push_back("line " + std::to_string(g.line) + ": the plane normal is zero");
        }
        break;
      case GeometryType::Isosurface:
        missing("variable");
        missing("values");
        break;
      case GeometryType::Threshold:
        missing("variable");
        if (!missing("range") && g.values.size() == 2 && g.values[0] > g.values[1]) {
          r_.errors.push_back("line " + std::to_string(g.line) + ": threshold range lo > hi");
        }
        break;
      case GeometryType::Box:
        if (!missing("lo") && !missing("hi")) {
          for (int d = 0; d < dim_; ++d) {
            if (g.lo[d] >= g.hi[d]) {
              r_.errors.push_back("line " + std::to_string(g.line) + ": box lo must be below hi");
              break;
            }
          }
        }
        break;
      case GeometryType::Sphere:
        missing("center");
        missing("radius");
        break;
      case GeometryType::Actions:
        missing("file");
        break;
      case GeometryType::Volume:
        break;
    }
    if (g.variables.empty()) g.variables = s.variables;
    if (g.image && g.image_variable.empty()) {
      const auto it = std::find_if(g.variables.begin(), g.variables.end(),
                                   [](const std::string& v) { return !is_vector_variable(v); });
      if (it == g.variables.end()) {
        r_.errors.push_back("line " + std::to_string(g.line) + ": \"output: image\" needs \"image_variable:\"" +
                            " (the variables are all vectors)");
      } else {
        g.image_variable = *it;
      }
    }
    if (g.frequency == 0) {
      r_.warnings.push_back("line " + std::to_string(g.line) + ": geometry " + g.label + " is off (frequency 0)");
    }
  }

 private:
  int dim_, nfield_;
  ParseResult& r_;
};

}  // namespace

const char* geometry_name(GeometryType t) {
  switch (t) {
    case GeometryType::Volume: return "volume";
    case GeometryType::Plane: return "plane";
    case GeometryType::Isosurface: return "isosurface";
    case GeometryType::Threshold: return "threshold";
    case GeometryType::Box: return "box";
    case GeometryType::Sphere: return "sphere";
    case GeometryType::Actions: return "actions";
  }
  return "?";
}

bool is_vector_variable(std::string_view n) { return n == "velocity" || n == "momentum" || n == "vorticity"; }

bool is_known_variable(std::string_view n, int nfield) {
  static const std::set<std::string_view> known = {"density",  "momentum", "energy",    "velocity", "pressure",
                                                   "mach",     "iblank",   "vorticity", "qcriterion",
                                                   "group",    "rank"};
  if (known.count(n)) return true;
  if (n.size() > 5 && n.substr(0, 5) == "field") {
    const auto num = n.substr(5);
    if (!std::all_of(num.begin(), num.end(), [](unsigned char c) { return std::isdigit(c); })) return false;
    if (num.size() > 1 && num[0] == '0') return false;
    return std::stoi(std::string(num)) < nfield;
  }
  return false;
}

bool Geometry::due(int step, bool final_step) const {
  if (frequency == 0 || step < start_step || step > end_step) return false;
  if (frequency < 0) return final_step;
  return step % frequency == 0 || final_step;
}

ParseResult parse_settings(std::string_view text, int dim, int nfield) {
  ParseResult r;
  Parser p(dim, nfield, r);
  Settings s;

  // split into entries
  std::vector<Entry> entries;
  int line = 0;
  std::size_t pos = 0;
  while (pos <= text.size()) {
    const auto nl = text.find('\n', pos);
    auto l = text.substr(pos, nl == std::string_view::npos ? std::string_view::npos : nl - pos);
    pos = nl == std::string_view::npos ? text.size() + 1 : nl + 1;
    ++line;
    if (const auto h = l.find('#'); h != std::string_view::npos) l = l.substr(0, h);
    const auto t = trim(l);
    if (t.empty()) continue;
    const auto c = t.find(':');
    if (c == std::string::npos) {
      r.errors.push_back("line " + std::to_string(line) + ": expected \"key: value\"");
      continue;
    }
    auto key = lower(trim(std::string_view(t).substr(0, c)));
    if (key.empty() || key.find_first_of(" \t") != std::string::npos) {
      r.errors.push_back("line " + std::to_string(line) + ": a key is a single word before ':'");
      continue;
    }
    entries.push_back({line, std::move(key), split_values(std::string_view(t).substr(c + 1))});
  }

  // globals, then geometries
  std::set<std::string> keys;  // keys of the current section (repeats are errors)
  Geometry* g = nullptr;
  auto close = [&] {
    if (g) p.finish(*g, s, keys, static_cast<int>(s.geometries.size()));
  };
  for (const auto& e : entries) {
    if (e.key == "geometry") {
      close();
      keys.clear();
      if (!p.count(e, 1, 1)) {
        g = nullptr;
        continue;
      }
      const auto it = geometry_types().find(lower(e.values[0]));
      if (it == geometry_types().end()) {
        p.error(e, "unknown type '" + e.values[0] + "' (volume, plane, isosurface, threshold, box, sphere, actions)");
        g = nullptr;
        continue;
      }
      Geometry ng;
      ng.type = it->second;
      ng.line = e.line;
      s.geometries.push_back(std::move(ng));
      g = &s.geometries.back();
      continue;
    }
    if (!keys.insert(e.key).second) {
      p.error(e, "repeated");
      continue;
    }
    if (g) p.geometry(e, *g);
    else p.global(e, s);
  }
  close();

  std::set<std::string> labels;
  for (const auto& geo : s.geometries) {
    if (!labels.insert(geo.label).second) {
      r.errors.push_back("line " + std::to_string(geo.line) + ": label '" + geo.label + "' is used twice");
    }
  }
  if (r.errors.empty()) r.settings = std::move(s);
  return r;
}

}  // namespace wake3d::insitu
