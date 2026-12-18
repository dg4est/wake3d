// Serial unit tests: input parsing, configuration, cell faces, surface extraction.
#include <cmath>
#include <cstdio>
#include <functional>
#include <string>
#include <vector>

#include "wake3d/config.hpp"
#include "wake3d/input_file.hpp"
#include "wake3d/log.hpp"
#include "wake3d/mesh.hpp"
#include "wake3d/surface_regrid.hpp"
#include "wake3d/turbulence.hpp"

namespace {

int g_failures = 0;

#define CHECK(cond)                                                          \
  do {                                                                       \
    if (!(cond)) {                                                           \
      std::fprintf(stderr, "%s:%d: CHECK failed: %s\n", __FILE__, __LINE__, #cond); \
      ++g_failures;                                                          \
    }                                                                        \
  } while (0)

bool throws(const std::function<void()>& f) {
  try {
    f();
  } catch (const wake3d::Error&) {
    return true;
  }
  return false;
}

void test_input_parsing() {
  using wake3d::InputFile;
  const auto f = InputFile::parse(
      "============================\n"
      "# WAKE3D DRIVER INPUT FILE #\n"
      "regrid_interval: 1\n"
      "retart_counter: 0000000\n"
      "ncyc: 40   # trailing comment\n"
      "v#isit_so_file: ./x.so\n"
      "group0: 0 2160    # group{#}: solver_so_id num_cores\n"
      "translation1: 1.5, -2 3e-1\n"
      "so0: ./symlibs/libdg4est3d.so\n"
      "ncyc: 99\n"
      "bad_int: 1.5\n",
      "test");
  CHECK(f.get_int("regrid_interval") == 1);
  CHECK(f.get_int("ncyc") == 40);  // first value wins
  CHECK(f.duplicate_keys().size() == 1);
  CHECK(!f.has("visit_so_file"));
  CHECK(!f.has("v"));
  auto g = f.get_ints("group0", 2);
  CHECK(g && (*g)[0] == 0 && (*g)[1] == 2160);
  auto t = f.get_doubles("translation1", 3);
  CHECK(t && (*t)[0] == 1.5 && (*t)[1] == -2.0 && std::fabs((*t)[2] - 0.3) < 1e-15);
  CHECK(f.get_string("so0") == std::string("./symlibs/libdg4est3d.so"));
  CHECK(throws([&] { (void)f.get_int("bad_int"); }));
  CHECK(throws([&] { (void)f.require_int("missing"); }));
  CHECK(!f.get_int("missing").has_value());

  const auto unused = f.unused_keys();
  bool found_typo = false;
  for (const auto& [k, line] : unused) found_typo |= (k == "retart_counter" && line == 4);
  CHECK(found_typo);
}

void test_config() {
  using wake3d::Config;
  using wake3d::InputFile;
  const std::string text =
      "number_groups: 2\n"
      "number_solver_so_files: 2\n"
      "group0: 1 2\n"
      "group1: 0 3\n"
      "so0: liba.so\n"
      "so1: libb.so\n"
      "tioga_so_file: libtioga.so\n"
      "translation1: 1 2 3\n"
      "tacc1: 0\n"
      "regrid_interval: 0\n"
      "overset_verbose_flag: -1\n"
      "dimension: 2\n";
  const auto in = InputFile::parse(text, "cfg");
  const Config c = Config::load(in, "input.wake3d", 3, 5);
  CHECK(c.group == 1);
  CHECK(c.dim == 2 && c.nfield == 4);
  CHECK(c.solver_lib() == "liba.so");
  CHECK(c.translation[0] == 1.0 && c.translation[2] == 3.0);
  CHECK(!c.time_accurate);
  CHECK(c.runtime.regrid_interval == wake3d::kNever);  // 0 no longer divides by zero
  CHECK(c.runtime.overset_verbose == wake3d::overset_mask::all);

  const Config c0 = Config::load(in, "input.wake3d", 0, 5);
  CHECK(c0.group == 0 && c0.solver_lib() == "libb.so" && c0.time_accurate);

  // ranks beyond the groups are an error
  CHECK(throws([&] { (void)Config::load(in, "input.wake3d", 0, 6); }));
  // a 3-value key with 2 values
  CHECK(throws([&] {
    (void)Config::load(InputFile::parse(text + "translation0: 1 2\n", "cfg"), "input.wake3d", 0, 5);
  }));
  // a direct verbosity mask is used as given
  const auto in2 = InputFile::parse(text + "", "cfg");
  CHECK(wake3d::read_overset_verbose(InputFile::parse("overset_verbose_flag: 5\n", "v")) == 5);
  CHECK(wake3d::read_overset_verbose(
            InputFile::parse("overset_time_conn: 1\noverset_stat_output: 1\n", "v")) ==
        (wake3d::overset_mask::time_conn | wake3d::overset_mask::stat_output));
  (void)in2;

  // exchange mode of the high-order grids
  CHECK(!c.face_exchange);
  CHECK(Config::load(InputFile::parse(text + "overset_exchange: face\n", "cfg"), "input.wake3d", 0, 5).face_exchange);
  CHECK(!Config::load(InputFile::parse(text + "overset_exchange: volume\n", "cfg"), "input.wake3d", 0, 5).face_exchange);
  CHECK(throws([&] {
    (void)Config::load(InputFile::parse(text + "overset_exchange: faces\n", "cfg"), "input.wake3d", 0, 5);
  }));

  // coupling in time
  CHECK(c.coupling == Config::Coupling::Lagged && c.window_iterations == 0 && c.window_repeat);
  const Config ex = Config::load(InputFile::parse(text + "overset_coupling: extrapolate\noverset_time_samples: 3\n", "cfg"),
                                 "input.wake3d", 0, 5);
  CHECK(ex.coupling == Config::Coupling::Extrapolate && ex.time_samples == 3 && ex.window_iterations == 0);
  const Config it = Config::load(InputFile::parse(text + "overset_coupling: iterate\nwindow_repeat0: 0\n", "cfg"),
                                 "input.wake3d", 0, 5);
  CHECK(it.coupling == Config::Coupling::Iterate && it.time_samples == 2 && it.window_iterations == 1 && !it.window_repeat);
  CHECK(!c.receive_lagged && !ex.receive_lagged);

  // group names
  CHECK(c.groups[0].name.empty() && c.groups[1].name.empty());
  const auto named = [&](const std::string& group0) {
    std::string t = text;
    t.replace(t.find("group0: 1 2\n"), 12, "group0: " + group0 + "\n");
    return Config::load(InputFile::parse(t, "cfg"), "input.wake3d", 0, 5);
  };
  CHECK(named("1 2 \"turbine 1, blade 1\"").groups[0].name == "turbine 1, blade 1");
  CHECK(named("1, 2, \"turbine 1, blade 1\"").groups[0].name == "turbine 1, blade 1");
  CHECK(named("1 2 tower 3").groups[0].name == "tower 3");
  CHECK(named("1 2 \"tower\"   # comment").groups[0].name == "tower");
  CHECK(named("1 2 \"tower\"").groups[0].nprocs == 2);
  CHECK(throws([&] { (void)named("1 2 \"tower"); }));
  CHECK(throws([&] { (void)named("1 2 to\"wer"); }));
  CHECK(throws([&] { (void)named("1 \"tower\""); }));

  // which groups print their own timing lines
  using GroupTiming = wake3d::RuntimeOptions::GroupTiming;
  CHECK(c.runtime.group_timing == GroupTiming::Auto && c.runtime.group_timing_list.empty());
  const auto timing = [&](const std::string& value) {
    return Config::load(InputFile::parse(text + "group_timing_groups: " + value + "\n", "cfg"), "input.wake3d", 0, 5)
        .runtime;
  };
  CHECK(timing("all").group_timing == GroupTiming::All);
  CHECK(timing("none").group_timing == GroupTiming::None);
  const auto listed = timing("0 4, 40");
  CHECK(listed.group_timing == GroupTiming::List && listed.group_timing_list == std::vector<int>({0, 4, 40}));
  CHECK(throws([&] { (void)timing("all 3"); }));
  CHECK(throws([&] { (void)timing("4 none"); }));
  CHECK(throws([&] { (void)timing("four"); }));
  CHECK(throws([&] { (void)timing("-1"); }));
  // per group: lagged receptors (group 0 here; rank 4 is in group 1, made unsteady)
  std::string unsteady = text;
  unsteady.replace(unsteady.find("tacc1: 0"), 8, "tacc1: 1");
  const InputFile mixed = InputFile::parse(unsteady + "overset_coupling: extrapolate\noverset_coupling0: lagged\n", "cfg");
  CHECK(Config::load(mixed, "input.wake3d", 0, 5).receive_lagged);
  CHECK(!Config::load(mixed, "input.wake3d", 4, 5).receive_lagged);
  CHECK(!Config::load(InputFile::parse(text + "overset_coupling0: lagged\n", "cfg"), "input.wake3d", 0, 5).receive_lagged);
  CHECK(!Config::load(InputFile::parse(text + "overset_coupling: extrapolate\noverset_coupling0: extrapolate\n", "cfg"),
                      "input.wake3d", 0, 5).receive_lagged);
  for (const char* bad : {"overset_coupling: tight\n", "overset_coupling: extrapolate\noverset_time_samples: 1\n",
                          "overset_coupling: iterate\noverset_window_iterations: 0\n",
                          "overset_coupling: extrapolate\ntacc0: 0\n",
                          "overset_coupling: extrapolate\noverset_coupling0: iterate\n",
                          "overset_coupling: extrapolate\noverset_coupling0: lag\n"}) {
    CHECK(throws([&] { (void)Config::load(InputFile::parse(text + bad, "cfg"), "input.wake3d", 0, 5); }));
  }

  // turbulence exchange: options of this rank's group (rank 4 is in the last group)
  CHECK(!c.accept_turbulence && c.turbulence_value.empty());
  const auto int2 = InputFile::parse(text + "accept_turbulence0: 1\nturbulence_value0: 1e-3 2.5\n", "cfg");
  const Config t0 = Config::load(int2, "input.wake3d", 0, 5), t1 = Config::load(int2, "input.wake3d", 4, 5);
  CHECK(t0.accept_turbulence && t0.turbulence_value == std::vector<double>({1e-3, 2.5}));
  CHECK(!t1.accept_turbulence && t1.turbulence_value.empty());
  CHECK(throws([&] {
    (void)Config::load(InputFile::parse(text + "turbulence_value0: 1 x\n", "cfg"), "input.wake3d", 0, 5);
  }));
  CHECK(wake3d::turbulence_family(7) == wake3d::turbulence_family(4));
  CHECK(wake3d::turbulence_family(5) != wake3d::turbulence_family(6));

  // composite bodies (abutting meshes)
  CHECK(c.composites.empty());
  const auto inc = InputFile::parse(text +
                                        "number_composite_bodies: 1\n"
                                        "composite0: 2 1 0   # tower on the ground\n"
                                        "composite_dominance0: 1 0\n",
                                    "cfg");
  const Config cc = Config::load(inc, "input.wake3d", 0, 5);
  CHECK(cc.composites.size() == 1);
  CHECK(cc.composites[0].groups == std::vector<int>({1, 0}));
  CHECK(cc.composites[0].dominance == std::vector<int>({1, 0}));
  CHECK(cc.composites[0].search_tol == wake3d::kCompositeSearchTol);
  const Config ct = Config::load(
      InputFile::parse(text + "number_composite_bodies: 1\ncomposite0: 1 1\ncomposite_search_tol0: 1e-4\n", "cfg"),
      "input.wake3d", 0, 5);
  CHECK(ct.composites[0].dominance == std::vector<int>({0}) && ct.composites[0].search_tol == 1e-4);
  auto bad = [&](const std::string& extra) {
    return throws([&] { (void)Config::load(InputFile::parse(text + extra, "cfg"), "input.wake3d", 0, 5); });
  };
  CHECK(bad("number_composite_bodies: 1\n"));                                      // composite0 missing
  CHECK(bad("number_composite_bodies: 1\ncomposite0: 2 0\n"));                    // too few groups
  CHECK(bad("number_composite_bodies: 1\ncomposite0: 2 0 2\n"));                  // no group 2
  CHECK(bad("number_composite_bodies: 1\ncomposite0: 2 1 1\n"));                  // listed twice
  CHECK(bad("number_composite_bodies: 1\ncomposite0: 0\n"));                      // empty
  CHECK(bad("number_composite_bodies: 1\ncomposite0: 1 0\ncomposite_search_tol0: -1\n"));

  // bodies that go into the ground
  CHECK(c.buried_bases.empty());
  const Config cb = Config::load(
      InputFile::parse(text + "number_buried_bases: 1\nburied_base0: 1 -2 0.5   # tower\n", "cfg"), "input.wake3d", 0, 5);
  CHECK(cb.buried_bases.size() == 1 && cb.buried_bases[0].group == 1);
  CHECK(cb.buried_bases[0].direction == -2 && cb.buried_bases[0].depth == 0.5);
  CHECK(bad("number_buried_bases: 1\n"));                                          // buried_base0 missing
  const Config cm = Config::load(
      InputFile::parse(text + "number_buried_bases: 1\nburied_base0: 1 -2\n", "cfg"), "input.wake3d", 0, 5);
  CHECK(cm.buried_bases.size() == 1 && cm.buried_bases[0].depth == 0.0);            // (TIOGA finds the depth)
  CHECK(bad("number_buried_bases: 1\nburied_base0: 1\n"));                         // no direction
  // the direction by name: x, y, z with an optional sign
  const auto axis = [&](const std::string& d) {
    return Config::load(InputFile::parse(text + "number_buried_bases: 1\nburied_base0: 1 " + d + "\n", "cfg"),
                        "input.wake3d", 0, 5)
        .buried_bases[0]
        .direction;
  };
  CHECK(axis("-y") == -2 && axis("y") == 2 && axis("+y") == 2 && axis("-x") == -1 && axis("+x") == 1);
  CHECK(axis("Y") == 2 && axis("2") == 2 && axis("-1") == -1);
  CHECK(bad("number_buried_bases: 1\nburied_base0: 1 -z\n"));                     // no z in 2D
  CHECK(bad("number_buried_bases: 1\nburied_base0: 1 -3\n"));                     // no axis 3 in 2D
  CHECK(bad("number_buried_bases: 1\nburied_base0: 1 0\n"));
  CHECK(bad("number_buried_bases: 1\nburied_base0: 1 down\n"));
  CHECK(bad("number_buried_bases: 1\nburied_base0: 1 --z\n"));
  CHECK(bad("number_buried_bases: 1\nburied_base0: 1 -zz\n"));
  CHECK(bad("number_buried_bases: 1\nburied_base0: 1 -2 deep\n"));                 // not a number
  CHECK(bad("number_buried_bases: 1\nburied_base0: 1 -2 0.5 2\n"));                // too many values
  CHECK(bad("number_buried_bases: 1\nburied_base0: 2 -2 0.5\n"));                  // no group 2
  CHECK(bad("number_buried_bases: 1\nburied_base0: 1 3 0.5\n"));                   // no such axis
  CHECK(bad("number_buried_bases: 1\nburied_base0: 1 -2 0\n"));                    // not buried
  CHECK(bad("number_buried_bases: 2\nburied_base0: 1 -2 1\nburied_base1: 1 -2 1\n"));  // listed twice
}

void test_sliding_config() {
  using wake3d::Config;
  using wake3d::InputFile;
  using wake3d::SlidingMode;
  const std::string text =
      "number_groups: 3\n"
      "number_solver_so_files: 1\n"
      "group0: 0 1\n"
      "group1: 0 1\n"
      "group2: 0 1\n"
      "so0: liba.so\n"
      "tioga_so_file: libtioga.so\n";
  auto load = [&](const std::string& extra) {
    return Config::load(InputFile::parse(text + extra, "cfg"), "input.wake3d", 0, 3);
  };
  CHECK(load("").sliding.empty());
  const Config c = load(
      "number_sliding_interfaces: 2\n"
      "sliding0: overlap 2 1  1 3 1  2 1 3   # blade 3 root in hub socket 3\n"
      "sliding1: abutting 1 2  1 4 1  2 1 4\n");
  CHECK(c.sliding.size() == 2);
  CHECK(c.sliding[0].mode == SlidingMode::Overlap && c.sliding[0].layers == 2 && c.sliding[0].master == 1);
  CHECK(c.sliding[0].side[0].group == 1 && c.sliding[0].side[0].body == 3 && c.sliding[0].side[0].id == 1);
  CHECK(c.sliding[0].side[1].group == 2 && c.sliding[0].side[1].body == 1 && c.sliding[0].side[1].id == 3);
  CHECK(c.sliding[1].mode == SlidingMode::Abutting && c.sliding[1].master == 2);
  // numeric modes
  CHECK(load("number_sliding_interfaces: 1\nsliding0: 1 1 1 1 1 1 2 1 1\n").sliding[0].mode == SlidingMode::Overlap);
  // errors
  CHECK(throws([&] { (void)load("number_sliding_interfaces: 1\n"); }));                                 // missing line
  CHECK(throws([&] { (void)load("number_sliding_interfaces: 1\nsliding0: overlap 1 1 1 1 1 2 1\n"); }));  // short
  CHECK(throws([&] { (void)load("number_sliding_interfaces: 1\nsliding0: overlap 1 1 1 1 1 2 1 1 9\n"); }));  // long
  CHECK(throws([&] { (void)load("number_sliding_interfaces: 1\nsliding0: glued 1 1 1 1 1 2 1 1\n"); }));
  CHECK(throws([&] { (void)load("number_sliding_interfaces: 1\nsliding0: overlap 0 1 1 1 1 2 1 1\n"); }));  // layers
  CHECK(throws([&] { (void)load("number_sliding_interfaces: 1\nsliding0: overlap 1 3 1 1 1 2 1 1\n"); }));  // master
  CHECK(throws([&] { (void)load("number_sliding_interfaces: 1\nsliding0: overlap 1 1 1 1 1 3 1 1\n"); }));  // group
  CHECK(throws([&] { (void)load("number_sliding_interfaces: 1\nsliding0: overlap 1 1 1 0 1 2 1 1\n"); }));  // body
  CHECK(throws([&] { (void)load("number_sliding_interfaces: 1\nsliding0: overlap 1 1 1 1 1 1 1 2\n"); }));  // same body
  // abutting faces of one body are allowed (a periodic-like seam in one mesh)
  CHECK(load("number_sliding_interfaces: 1\nsliding0: abutting 1 1 1 1 1 1 1 2\n").sliding.size() == 1);
}

void test_cell_faces() {
  using namespace wake3d;
  CHECK(cell_type_from_vertices(2, 3) == CellType::Tri);
  CHECK(cell_type_from_vertices(3, 4) == CellType::Tet);
  CHECK(!cell_type_from_vertices(2, 5).has_value());
  CHECK(!cell_type_from_vertices(3, 7).has_value());
  // every face of a cell uses distinct vertices of that cell
  for (int t = 0; t < kNumCellTypes; ++t) {
    const auto type = static_cast<CellType>(t);
    const CellFaces& cf = cell_faces(type);
    int uses[8] = {};
    for (int f = 0; f < cf.nfaces; ++f) {
      for (int k = 0; k < cf.face_vertices(f); ++k) {
        CHECK(cf.face[f][k] >= 0 && cf.face[f][k] < nodes_per_cell(type));
        ++uses[cf.face[f][k]];
      }
    }
    // closed surface: in 3D each vertex is on >= 3 faces, in 2D on 2 edges
    for (int v = 0; v < nodes_per_cell(type); ++v) CHECK(uses[v] >= (t < 2 ? 2 : 3));
  }
}

void test_surface_2d() {
  using namespace wake3d;
  // 2x2 quads on [0,2]^2; nodes numbered row by row (1-based)
  std::vector<double> xyz;
  for (int j = 0; j < 3; ++j)
    for (int i = 0; i < 3; ++i) xyz.insert(xyz.end(), {double(i), double(j)});
  std::vector<int> conn;
  for (int j = 0; j < 2; ++j)
    for (int i = 0; i < 2; ++i) {
      const int n0 = j * 3 + i + 1;
      conn.insert(conn.end(), {n0, n0 + 1, n0 + 4, n0 + 3});
    }
  MeshView m;
  m.dim = 2;
  m.nnode = 9;
  m.block(CellType::Quad) = CellBlock{4, conn.data()};
  std::vector<unsigned char> on(9, 1);
  on[4] = 0;  // the center node is interior
  const BoundarySurface s = extract_boundary_surface(m, xyz, on);
  CHECK(s.nnode == 8);
  CHECK(s.face_count(0, 2) == 8);  // 8 boundary segments
  for (double h : s.h) CHECK(std::fabs(h - 1.0) < 1e-14);
}

void test_surface_3d() {
  using namespace wake3d;
  // one unit hex: all six faces are boundary quads
  std::vector<double> xyz = {0, 0, 0, 1, 0, 0, 1, 1, 0, 0, 1, 0, 0, 0, 1, 1, 0, 1, 1, 1, 1, 0, 1, 1};
  std::vector<int> conn = {1, 2, 3, 4, 5, 6, 7, 8};
  MeshView m;
  m.dim = 3;
  m.nnode = 8;
  m.block(CellType::Hex) = CellBlock{1, conn.data()};
  std::vector<unsigned char> on(8, 1);
  const BoundarySurface s = extract_boundary_surface(m, xyz, on);
  CHECK(s.nnode == 8);
  CHECK(s.face_count(0, 3) == 0 && s.face_count(1, 3) == 6);
  for (double h : s.h) CHECK(std::fabs(h - 1.0) < 1e-14);
  // a face is only taken when all its nodes are on the boundary
  on[7] = 0;
  CHECK(extract_boundary_surface(m, xyz, on).face_count(1, 3) == 3);
}

}  // namespace

int main() {
  wake3d::log::set_rank(1);  // keep root-only warnings quiet
  test_input_parsing();
  test_config();
  test_sliding_config();
  test_cell_faces();
  test_surface_2d();
  test_surface_3d();
  if (g_failures) {
    std::fprintf(stderr, "%d check(s) failed\n", g_failures);
    return 1;
  }
  std::printf("all unit tests passed\n");
  return 0;
}
