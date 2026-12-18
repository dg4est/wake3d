#include "wake3d/config.hpp"

#include <algorithm>
#include <cctype>
#include <cstdlib>
#include <sstream>

#include "wake3d/log.hpp"

namespace wake3d {
namespace {

std::string key(const char* stem, int i) { return log::format("%s%d", stem, i); }

/** sliding<i>: <abutting|overlap> <layers> <master> <groupA> <bodyA> <idA>
 *  <groupB> <bodyB> <idB> */
SlidingInterfaceSpec parse_sliding(const std::string& text, int i, int ngroups) {
  const std::string k = key("sliding", i);
  std::istringstream ss(text);
  std::string mode;
  SlidingInterfaceSpec s;
  ss >> mode >> s.layers >> s.master;
  for (SlidingSideSpec& side : s.side) ss >> side.group >> side.body >> side.id;
  std::string extra;
  if (ss.fail() || (ss >> extra)) {
    throw Error(log::format("%s: expected '<abutting|overlap> <layers> <master> <groupA> <bodyA> <idA> <groupB> "
                            "<bodyB> <idB>', got '%s'",
                            k.c_str(), text.c_str()),
                true);
  }
  if (mode == "abutting" || mode == "0") {
    s.mode = SlidingMode::Abutting;
  } else if (mode == "overlap" || mode == "1") {
    s.mode = SlidingMode::Overlap;
  } else {
    throw Error(log::format("%s: mode '%s' is not abutting or overlap", k.c_str(), mode.c_str()), true);
  }
  if (s.layers < 1) throw Error(log::format("%s: layers %d must be at least 1", k.c_str(), s.layers), true);
  if (s.master != 1 && s.master != 2) {
    throw Error(log::format("%s: master side %d must be 1 or 2", k.c_str(), s.master), true);
  }
  for (const SlidingSideSpec& side : s.side) {
    if (side.group < 0 || side.group >= ngroups || side.body < 1 || side.id < 1) {
      throw Error(log::format("%s: side (group %d, body %d, boundary %d): group in 0..%d, body and boundary from 1",
                              k.c_str(), side.group, side.body, side.id, ngroups - 1),
                  true);
    }
  }
  if (s.side[0].group == s.side[1].group && s.side[0].body == s.side[1].body &&
      s.mode == SlidingMode::Overlap) {
    throw Error(log::format("%s: an overlap interface needs two different bodies", k.c_str()), true);
  }
  return s;
}

/** Every input key the driver reads, so typos can be reported. Per-group and
 *  per-solver keys are matched by stem. */
void mark_known_keys(const InputFile& in, int ngroups, int nsolvers, int ncomposites, int nburied) {
  static constexpr const char* scalar[] = {
      "number_groups", "number_solver_so_files", "number_sliding_interfaces", "dimension", "number_fields", "regrid_interval",
      "plot_interval", "restart_counter", "atm_group", "number_time_steps", "off_body_group", "ncyc",
      "spin_test", "mesh_motion", "regrid_surface", "variable_ncyc_flag", "tioga_so_file",
      "visit_so_file", "insitu_so_file", "insitu_input_file", "solver_shutdown", "overset_verbose_flag",
      "overset_stat_output", "overset_stat_holemap", "overset_time_register",
      "overset_time_profile", "overset_time_conn", "overset_time_connhigh", "overset_time_update",
      "number_composite_bodies", "number_buried_bases", "overset_exchange",
      "overset_coupling", "overset_time_samples", "overset_window_iterations", "group_timing_groups"};
  for (const char* k : scalar) (void)in.has(k), (void)in.get_string(k);
  for (int g = 0; g < ngroups; ++g) {
    for (const char* stem : {"group", "translation", "receptor_only", "tacc", "restart_replicate_transform",
                             "accept_turbulence", "turbulence_value", "window_repeat", "overset_coupling"}) {
      (void)in.get_string(key(stem, g));
    }
  }
  for (int s = 0; s < nsolvers; ++s) (void)in.get_string(key("so", s));
  const int nsliding = in.get_int_or("number_sliding_interfaces", 0);
  for (int i = 0; i < nsliding; ++i) (void)in.get_string(key("sliding", i));
  for (int b = 0; b < ncomposites; ++b) {
    for (const char* stem : {"composite", "composite_dominance", "composite_search_tol"}) (void)in.get_string(key(stem, b));
  }
  for (int b = 0; b < nburied; ++b) (void)in.get_string(key("buried_base", b));
}

/** composite{#}: <n> <group> ... (n groups), composite_dominance{#}: <n flags>,
 *  composite_search_tol{#}: <tolerance>. */
std::vector<CompositeSpec> read_composites(const InputFile& in, int ngroups) {
  const int n = in.get_int_or("number_composite_bodies", 0);
  if (n < 0) throw Error(log::format("number_composite_bodies must not be negative: %d", n), true);
  std::vector<CompositeSpec> out;
  for (int b = 0; b < n; ++b) {
    const std::string k = key("composite", b);
    const auto count = in.get_int(k);
    if (!count) throw Error(log::format("mandatory keyword '%s:' not found (number_composite_bodies: %d)", k.c_str(), n), true);
    if (*count < 1) throw Error(log::format("%s: needs at least one group", k.c_str()), true);
    const auto v = in.get_ints(k, static_cast<std::size_t>(*count) + 1);
    CompositeSpec spec;
    spec.groups.assign(v->begin() + 1, v->end());
    for (std::size_t i = 0; i < spec.groups.size(); ++i) {
      const int g = spec.groups[i];
      if (g < 0 || g >= ngroups) throw Error(log::format("%s: group %d is not in 0..%d", k.c_str(), g, ngroups - 1), true);
      for (std::size_t j = 0; j < i; ++j) {
        if (spec.groups[j] == g) throw Error(log::format("%s: group %d is listed twice", k.c_str(), g), true);
      }
    }
    spec.dominance.assign(spec.groups.size(), 0);
    if (auto d = in.get_ints(key("composite_dominance", b), spec.groups.size())) {
      for (std::size_t i = 0; i < d->size(); ++i) spec.dominance[i] = ((*d)[i] != 0) ? 1 : 0;
    }
    spec.search_tol = in.get_double(key("composite_search_tol", b)).value_or(kCompositeSearchTol);
    if (!(spec.search_tol >= 0.0)) {
      throw Error(log::format("composite_search_tol%d must not be negative: %g", b, spec.search_tol), true);
    }
    out.push_back(std::move(spec));
  }
  return out;
}

/** group<g>: <solver> <ranks> [name]: the name is the rest of the line after the
 *  two numbers, in double quotes or not ("turbine 1, blade 1"); empty if none. */
std::string group_name(const std::string& value, int g) {
  // skip the two numbers (separated by spaces or commas)
  std::size_t at = 0;
  for (int field = 0; field < 2; ++field) {
    at = value.find_first_not_of(" \t,", at);
    at = at == std::string::npos ? value.size() : value.find_first_of(" \t,", at);
    if (at == std::string::npos) at = value.size();
  }
  at = value.find_first_not_of(" \t,", at);
  if (at == std::string::npos) return {};
  std::string name = value.substr(at);
  name.erase(name.find_last_not_of(" \t") + 1);
  if (name.front() == '"') {
    if (name.size() < 2 || name.back() != '"')
      throw Error(log::format("group%d: the name %s has no closing double quote", g, name.c_str()), true);
    name = name.substr(1, name.size() - 2);
  }
  if (name.find('"') != std::string::npos)
    throw Error(log::format("group%d: a double quote inside the name: %s", g, name.c_str()), true);
  return name;
}

/** A buried base's direction: an axis number (-3..3, not 0) or x, y, z with an
 *  optional sign (-z: down in z, the same as -3). 0 if it is neither. */
int parse_axis(const std::string& word) {
  std::string w = word;
  int sign = 1;
  if (!w.empty() && (w[0] == '+' || w[0] == '-')) {
    sign = w[0] == '-' ? -1 : 1;
    w.erase(0, 1);
  }
  if (w.size() == 1 && std::string("xyzXYZ").find(w[0]) != std::string::npos)
    return sign * (1 + static_cast<int>(std::string("xyz").find(static_cast<char>(std::tolower(w[0])))));
  char* end = nullptr;
  const long v = std::strtol(word.c_str(), &end, 10);
  if (word.empty() || *end != '\0') return 0;
  return static_cast<int>(v);
}

/** buried_base{#}: <group> <direction> [<depth>]. */
std::vector<BuriedBaseSpec> read_buried_bases(const InputFile& in, int ngroups, int dim,
                                              const std::vector<CompositeSpec>& composites) {
  const int n = in.get_int_or("number_buried_bases", 0);
  if (n < 0) throw Error(log::format("number_buried_bases must not be negative: %d", n), true);
  std::vector<BuriedBaseSpec> out;
  for (int b = 0; b < n; ++b) {
    const std::string k = key("buried_base", b);
    const auto text = in.get_string(k);
    if (!text) throw Error(log::format("mandatory keyword '%s:' not found (number_buried_bases: %d)", k.c_str(), n), true);
    BuriedBaseSpec spec;
    std::istringstream is(*text);
    std::string rest, direction;
    bool ok = static_cast<bool>(is >> spec.group >> direction);
    if (ok) {
      spec.direction = parse_axis(direction);
      if (spec.direction == 0)
        throw Error(log::format("%s: direction '%s' is not an axis (x, y, z with an optional sign, or -%d..%d, not 0)",
                                k.c_str(), direction.c_str(), dim, dim),
                    true);
    }
    const bool given = ok && !(is >> std::ws).eof();
    if (given) ok = static_cast<bool>(is >> spec.depth) && !(is >> rest);
    if (!ok) throw Error(log::format("%s: expected <group> <direction> [<depth>]: '%s'", k.c_str(), text->c_str()), true);
    if (spec.group < 0 || spec.group >= ngroups) {
      throw Error(log::format("%s: group %d is not in 0..%d", k.c_str(), spec.group, ngroups - 1), true);
    }
    if (spec.direction == 0 || std::abs(spec.direction) > dim) {
      throw Error(log::format("%s: direction '%s' is not an axis of a %dD case", k.c_str(), direction.c_str(), dim), true);
    }
    if (given && !(spec.depth > 0.0)) throw Error(log::format("%s: the depth must be positive: %g", k.c_str(), spec.depth), true);
    for (const BuriedBaseSpec& other : out) {
      if (other.group == spec.group) throw Error(log::format("%s: group %d is listed twice", k.c_str(), spec.group), true);
    }
    for (const CompositeSpec& c : composites) {
      if (std::find(c.groups.begin(), c.groups.end(), spec.group) != c.groups.end()) {
        log::warn("%s: group %d is also in a composite body; a buried body overlaps the ground's mesh and does not "
                  "abut it", k.c_str(), spec.group);
      }
    }
    out.push_back(spec);
  }
  return out;
}

/** One or more numbers. */
std::vector<double> parse_values(const std::string& text, const std::string& name) {
  std::istringstream is(text);
  std::vector<double> out;
  for (double v = 0.0; is >> v;) out.push_back(v);
  if (out.empty() || !is.eof()) throw Error(log::format("%s: expected numbers: '%s'", name.c_str(), text.c_str()));
  return out;
}

void sanitize_initial(RuntimeOptions& rt) {
  if (rt.number_time_steps < 0) rt.number_time_steps = 10000000;
  // 0 used to divide by zero in the step loop: it now means "never"
  if (rt.regrid_interval < 0) rt.regrid_interval = rt.number_time_steps + 1;
  if (rt.plot_interval < 0) rt.plot_interval = rt.number_time_steps + 1;
  if (rt.regrid_interval == 0) rt.regrid_interval = kNever;
  if (rt.plot_interval == 0) rt.plot_interval = kNever;
}

void sanitize_reload(RuntimeOptions& rt) {
  if (rt.plot_interval <= 0) rt.plot_interval = kNever;
  if (rt.regrid_interval <= 0) rt.regrid_interval = kNever;
  if (rt.number_time_steps <= 0) rt.number_time_steps = kNever;
}

/** group_timing_groups: all | none | <group> <group> ... (spaces or commas) */
void read_group_timing(const InputFile& in, RuntimeOptions& rt) {
  const auto text = in.get_string("group_timing_groups");
  rt.group_timing = RuntimeOptions::GroupTiming::Auto;
  rt.group_timing_list.clear();
  if (!text) return;
  std::string value = *text;
  std::replace(value.begin(), value.end(), ',', ' ');
  std::istringstream ss(value);
  std::string word;
  while (ss >> word) {
    if (word == "all" || word == "none") {
      if (!rt.group_timing_list.empty() || rt.group_timing != RuntimeOptions::GroupTiming::Auto)
        throw Error(log::format("group_timing_groups: '%s' must be the only value, got '%s'", word.c_str(),
                                text->c_str()),
                    true);
      rt.group_timing = word == "all" ? RuntimeOptions::GroupTiming::All : RuntimeOptions::GroupTiming::None;
      continue;
    }
    char* end = nullptr;
    const long g = std::strtol(word.c_str(), &end, 10);
    if (word.empty() || *end != '\0' || g < 0 || rt.group_timing != RuntimeOptions::GroupTiming::Auto)
      throw Error(log::format("group_timing_groups: expected 'all', 'none' or group numbers, got '%s'", text->c_str()),
                  true);
    rt.group_timing_list.push_back(static_cast<int>(g));
  }
  if (!rt.group_timing_list.empty()) rt.group_timing = RuntimeOptions::GroupTiming::List;
}

void read_runtime(const InputFile& in, RuntimeOptions& rt) {
  rt.regrid_interval = in.get_int_or("regrid_interval", rt.regrid_interval);
  rt.plot_interval = in.get_int_or("plot_interval", rt.plot_interval);
  rt.number_time_steps = in.get_int_or("number_time_steps", rt.number_time_steps);
  rt.ncyc = in.get_int_or("ncyc", rt.ncyc);
  rt.variable_ncyc = in.get_int_or("variable_ncyc_flag", rt.variable_ncyc ? 1 : 0) != 0;
  rt.overset_verbose = read_overset_verbose(in);
  read_group_timing(in, rt);
}

}  // namespace

int read_overset_verbose(const InputFile& in) {
  const int flag = in.get_int_or("overset_verbose_flag", 0);
  if (flag == -1) return overset_mask::all;
  if (flag != 0) return flag;  // a bit mask given directly

  struct Bit {
    const char* key;
    int mask;
  };
  static constexpr Bit bits[] = {
      {"overset_stat_output", overset_mask::stat_output},
      {"overset_stat_holemap", overset_mask::stat_holemap},
      {"overset_time_register", overset_mask::time_register},
      {"overset_time_profile", overset_mask::time_profile},
      {"overset_time_conn", overset_mask::time_conn},
      {"overset_time_connhigh", overset_mask::time_connhigh},
      {"overset_time_update", overset_mask::time_update},
  };
  int mask = 0;
  for (const Bit& b : bits)
    if (in.get_int_or(b.key, 0) != 0) mask |= b.mask;
  return mask;
}

Config Config::load(const InputFile& in, const std::filesystem::path& path, int world_rank,
                    int world_size) {
  Config c;
  c.input_file = std::filesystem::absolute(path);

  const int ngroups = in.require_int("number_groups");
  const int nsolvers = in.require_int("number_solver_so_files");
  if (ngroups < 1) throw Error(log::format("need at least one group: number_groups: %d", ngroups), true);
  if (nsolvers < 1) {
    throw Error(log::format("need at least one solver: number_solver_so_files: %d", nsolvers), true);
  }

  c.dim = in.get_int_or("dimension", 3);
  if (c.dim != 2 && c.dim != 3) throw Error(log::format("dimension must be 2 or 3: %d", c.dim), true);
  c.nfield = in.get_int_or("number_fields", c.dim + 2);
  if (c.nfield < 1) throw Error(log::format("number_fields must be positive: %d", c.nfield), true);

  c.restart_counter = in.get_int_or("restart_counter", 0);
  if (c.restart_counter < 0) c.restart_counter = 0;
  c.atm_group = in.get_int_or("atm_group", -1);
  c.off_body_group = in.get_int_or("off_body_group", -1);
  c.spin_test = in.get_int_or("spin_test", 0) != 0;
  c.mesh_motion = in.get_int_or("mesh_motion", 0) != 0 || c.spin_test;  // spin test rotates the near-body
  c.regrid_surface = in.get_int_or("regrid_surface", 0) != 0;
  c.solver_shutdown = in.get_int_or("solver_shutdown", 1) != 0;

  const std::string exchange = in.get_string("overset_exchange").value_or("volume");
  if (exchange != "volume" && exchange != "face") {
    throw Error(log::format("overset_exchange must be volume or face: '%s'", exchange.c_str()), true);
  }
  c.face_exchange = (exchange == "face");

  const std::string coupling = in.get_string("overset_coupling").value_or("lagged");
  if (coupling == "extrapolate") {
    c.coupling = Coupling::Extrapolate;
  } else if (coupling == "iterate") {
    c.coupling = Coupling::Iterate;
  } else if (coupling != "lagged") {
    throw Error(log::format("overset_coupling must be lagged, extrapolate or iterate: '%s'", coupling.c_str()), true);
  }
  c.time_samples = in.get_int_or("overset_time_samples", 2);
  if (c.time_samples < 2 || c.time_samples > 4) {
    throw Error(log::format("overset_time_samples must be 2, 3 or 4: %d", c.time_samples), true);
  }
  if (c.coupling == Coupling::Iterate) {
    c.window_iterations = in.get_int_or("overset_window_iterations", 1);
    if (c.window_iterations < 1) {
      throw Error(log::format("overset_window_iterations must be positive: %d", c.window_iterations), true);
    }
  }
  if (c.coupling != Coupling::Lagged && c.spin_test) {
    throw Error("spin_test moves the meshes without a solve: overset_coupling must be lagged", true);
  }

  read_runtime(in, c.runtime);
  sanitize_initial(c.runtime);

  // groups: contiguous rank ranges in group order
  int sum = 0;
  for (int g = 0; g < ngroups; ++g) {
    const auto v = in.get_ints(key("group", g), 2);
    if (!v) throw Error(log::format("mandatory keyword 'group%d:' not found", g), true);
    GroupSpec spec{(*v)[0], (*v)[1], group_name(*in.get_string(key("group", g)), g)};
    if (spec.solver_id < 0 || spec.solver_id >= nsolvers) {
      throw Error(log::format("group%d: solver id %d is not in 0..%d", g, spec.solver_id, nsolvers - 1),
                  true);
    }
    if (spec.nprocs < 1) throw Error(log::format("group%d: needs at least one rank", g), true);
    if (world_rank >= sum && world_rank < sum + spec.nprocs) c.group = g;
    sum += spec.nprocs;
    c.groups.push_back(spec);
  }
  if (sum != world_size) {
    log::warn("total number of MPI ranks %d does not match the sum of the group ranks %d", world_size, sum);
  }
  if (sum < world_size) {
    throw Error(log::format("ranks %d..%d belong to no group", sum, world_size - 1), true);
  }

  c.solver_libs.resize(static_cast<std::size_t>(nsolvers));
  for (int s = 0; s < nsolvers; ++s) {
    // only the solvers some group uses are needed
    bool used = false;
    for (const GroupSpec& g : c.groups) used |= (g.solver_id == s);
    if (used) {
      c.solver_libs[static_cast<std::size_t>(s)] = in.require_string(key("so", s));
    } else {
      c.solver_libs[static_cast<std::size_t>(s)] = in.get_string(key("so", s)).value_or("");
    }
  }
  c.tioga_lib = in.require_string("tioga_so_file");
  c.composites = read_composites(in, ngroups);
  c.buried_bases = read_buried_bases(in, ngroups, c.dim, c.composites);

  if (auto v = in.get_doubles(key("translation", c.group), 3)) {
    c.translation = {(*v)[0], (*v)[1], (*v)[2]};
  }
  c.receptor_only = in.get_int_or(key("receptor_only", c.group), 0) != 0;
  c.time_accurate = in.get_int_or(key("tacc", c.group), 1) != 0;
  c.window_repeat = in.get_int_or(key("window_repeat", c.group), 1) != 0;
  if (const auto g = in.get_string(key("overset_coupling", c.group))) {
    if (*g == "lagged") {
      c.receive_lagged = c.coupling != Coupling::Lagged;
    } else if (*g != coupling) {
      throw Error(log::format("overset_coupling%d must be lagged or the same as overset_coupling (%s): '%s'",
                              c.group, coupling.c_str(), g->c_str()));
    }
  }
  if (c.coupling != Coupling::Lagged && !c.time_accurate) {
    throw Error(log::format("group %d is steady (tacc%d: 0): overset_coupling must be lagged", c.group, c.group));
  }
  c.accept_turbulence = in.get_int_or(key("accept_turbulence", c.group), 0) != 0;
  if (const auto text = in.get_string(key("turbulence_value", c.group))) {
    c.turbulence_value = parse_values(*text, key("turbulence_value", c.group));
  }
  c.restart_replicate = in.get_int_or(key("restart_replicate_transform", c.group), 0) != 0;

  c.insitu_lib = in.get_string("insitu_so_file").value_or("");
  {
    const std::filesystem::path f = in.get_string("insitu_input_file").value_or("input.insitu");
    c.insitu_input = (f.is_absolute() ? f : c.input_file.parent_path() / f).lexically_normal();
  }
  if (in.has("visit_so_file")) {
    log::warn("visit_so_file: VisIt Libsim support was removed; use insitu_so_file (Ascent). Ignored.");
  }

  if (c.atm_group >= 0 && c.dim == 2) throw Error("atm_group is 3D only", true);

  const int nsliding = in.get_int_or("number_sliding_interfaces", 0);
  for (int i = 0; i < nsliding; ++i) {
    const auto text = in.get_string(key("sliding", i));
    if (!text) throw Error(log::format("mandatory keyword 'sliding%d:' not found", i), true);
    c.sliding.push_back(parse_sliding(*text, i, ngroups));
  }

  if (log::is_root()) {
    mark_known_keys(in, ngroups, nsolvers, static_cast<int>(c.composites.size()),
                    static_cast<int>(c.buried_bases.size()));
    for (const auto& [k, line] : in.duplicate_keys()) {
      log::warn("%s line %d: '%s:' appears again; the first value is used", in.name().c_str(), line,
                k.c_str());
    }
    for (const auto& [k, line] : in.unused_keys()) {
      log::warn("%s line %d: unknown keyword '%s:' (ignored)", in.name().c_str(), line, k.c_str());
    }
  }
  return c;
}

void Config::reload_runtime(const InputFile& in) {
  read_runtime(in, runtime);
  sanitize_reload(runtime);
}

void Config::print_options() const {
  auto show = [](int v) { return v == kNever ? std::string("never") : std::to_string(v); };
  log::info("+==========================================+");
  log::info(" WAKE3D Optional Inputs:");
  log::info(" dimension: %d", dim);
  log::info(" number_fields: %d", nfield);
  log::info(" regrid_interval: %s", show(runtime.regrid_interval).c_str());
  log::info(" plot_interval: %s", show(runtime.plot_interval).c_str());
  log::info(" number_time_steps: %s", show(runtime.number_time_steps).c_str());
  log::info(" ncyc: %d", runtime.ncyc);
  log::info(" mesh_motion: %d", mesh_motion ? 1 : 0);
  if (coupling == Coupling::Lagged) {
    log::info(" overset_coupling: lagged");
  } else {
    log::info(" overset_coupling: %s, %d samples in time, %d repetition(s) of a step",
              coupling == Coupling::Iterate ? "iterate" : "extrapolate", time_samples, window_iterations);
  }
  log::info(" regrid_surface: %d", regrid_surface ? 1 : 0);
  log::info(" variable_ncyc_flag: %d", runtime.variable_ncyc ? 1 : 0);
  log::info(" overset_verbose_flag: %d", runtime.overset_verbose);
  switch (runtime.group_timing) {
    case RuntimeOptions::GroupTiming::Auto:
      log::info(" group_timing_groups: all up to %d groups, none above", kGroupTimingAuto);
      break;
    case RuntimeOptions::GroupTiming::All: log::info(" group_timing_groups: all"); break;
    case RuntimeOptions::GroupTiming::None: log::info(" group_timing_groups: none"); break;
    case RuntimeOptions::GroupTiming::List: {
      std::string list;
      for (int g : runtime.group_timing_list) list += log::format(" %d", g);
      log::info(" group_timing_groups:%s", list.c_str());
      break;
    }
  }
  for (std::size_t i = 0; i < sliding.size(); ++i) {
    const SlidingInterfaceSpec& s = sliding[i];
    log::info(" sliding%zu: %s, %d layer(s), master side %d: (group %d, body %d, boundary %d) | (group %d, body %d, "
              "boundary %d)",
              i, s.mode == SlidingMode::Overlap ? "overlap" : "abutting", s.layers, s.master, s.side[0].group,
              s.side[0].body, s.side[0].id, s.side[1].group, s.side[1].body, s.side[1].id);
  }
  log::info(" number_composite_bodies: %zu", composites.size());
  for (std::size_t b = 0; b < composites.size(); ++b) {
    std::string members, dom;
    for (std::size_t i = 0; i < composites[b].groups.size(); ++i) {
      members += log::format(" %d", composites[b].groups[i]);
      dom += log::format(" %d", composites[b].dominance[i]);
    }
    log::info(" composite%zu: groups%s, dominance%s, search_tol %g", b, members.c_str(), dom.c_str(),
              composites[b].search_tol);
  }
  for (std::size_t b = 0; b < buried_bases.size(); ++b) {
    const BuriedBaseSpec& s = buried_bases[b];
    log::info(" buried_base%zu: group %d, direction %d, depth %s", b, s.group, s.direction,
              s.depth > 0.0 ? log::format("%g", s.depth).c_str() : "found by TIOGA");
  }
  log::info("+==========================================+");
  log::info(" ");
}

}  // namespace wake3d
