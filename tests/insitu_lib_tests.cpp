// The in-situ library on synthetic 2D meshes, through its C interface: a
// low-order quad mesh, then the same mesh as "high-order" (p = 1) cells with
// solver-style create_donor_frac / donor_inclusion_test callbacks. Checks
// the outputs, the re-read of an edited input file, and that a bad edit
// keeps the previous settings.
//   wake3d_insitu_lib_tests <work dir>     (any number of ranks)
#include <conduit_relay_io_blueprint.hpp>
#include <mpi.h>

#include <chrono>
#include <cmath>
#include <cstdio>
#include <filesystem>
#include <fstream>
#include <set>
#include <string>
#include <thread>
#include <vector>

#include "wake3d_insitu.h"

namespace fs = std::filesystem;

namespace {

int g_failures = 0;
int g_rank = 0;

#define CHECK(cond)                                                                                \
  do {                                                                                             \
    if (!(cond)) {                                                                                 \
      std::fprintf(stderr, "rank %d %s:%d: CHECK failed: %s\n", g_rank, __FILE__, __LINE__, #cond); \
      ++g_failures;                                                                                \
    }                                                                                              \
  } while (0)

constexpr int nx = 8, ny = 6, nf = 4;
constexpr double gam = 1.4;

/** Conservative variables of a smooth flow at (x, y). */
void state(double x, double y, double* q) {
  const double rho = 1.0 + 0.1 * x, u = 0.5 + 0.2 * y, v = 0.1 * x, p = 1.0 / gam;
  q[0] = rho;
  q[1] = rho * u;
  q[2] = rho * v;
  q[3] = p / (gam - 1.0) + 0.5 * rho * (u * u + v * v);
}

struct Mesh {
  std::vector<double> xyz, soln, soln_ho;
  std::vector<int> conn, iblank, iblank_cell;
};
Mesh g_mesh;
constexpr int kGroup = 3;  // the wake3d group of the synthetic mesh
double g_x0 = 0.0;  // this rank's x offset

void build_mesh(int rank) {
  Mesh& m = g_mesh;
  g_x0 = 1.0 * rank;
  for (int j = 0; j <= ny; ++j)
    for (int i = 0; i <= nx; ++i) {
      const double x = g_x0 + 1.0 * i / nx, y = 1.0 * j / ny;
      m.xyz.insert(m.xyz.end(), {x, y});
      double q[nf];
      state(x, y, q);
      m.soln.insert(m.soln.end(), q, q + nf);
      m.iblank.push_back(i < 2 && j < 2 ? 0 : 1);  // a hole in the lower left corner
    }
  for (int j = 0; j < ny; ++j)
    for (int i = 0; i < nx; ++i) {
      const int n0 = j * (nx + 1) + i + 1;
      const int c[4] = {n0, n0 + 1, n0 + nx + 2, n0 + nx + 1};
      m.conn.insert(m.conn.end(), c, c + 4);
      m.iblank_cell.push_back(i == 0 && j == 0 ? 0 : 1);
      for (int a = 0; a < 4; ++a) {  // "modes": the vertex values
        const double* q = &m.soln[static_cast<std::size_t>(c[a] - 1) * nf];
        m.soln_ho.insert(m.soln_ho.end(), q, q + nf);
      }
    }
}

// p = 1 "solver": bilinear modes at the 4 vertices
void create_donor_frac(int* cell, double*, int* nfrac, int* index, double* frac, double* rst, int*) {
  const double r = rst[0], s = rst[1];
  frac[0] = 0.25 * (1 - r) * (1 - s);
  frac[1] = 0.25 * (1 + r) * (1 - s);
  frac[2] = 0.25 * (1 + r) * (1 + s);
  frac[3] = 0.25 * (1 - r) * (1 + s);
  *nfrac = 4;
  *index = (*cell - 1) * 4 * nf + 1;
}
void donor_inclusion_test(int* cell, double* x, int* pass, double* rst) {
  const int c = *cell - 1, i = c % nx, j = c / nx;
  const double hx = 1.0 / nx, hy = 1.0 / ny;
  rst[0] = 2.0 * (x[0] - (g_x0 + i * hx)) / hx - 1.0;
  rst[1] = 2.0 * (x[1] - j * hy) / hy - 1.0;
  *pass = std::fabs(rst[0]) <= 1 + 1e-12 && std::fabs(rst[1]) <= 1 + 1e-12;
}

wake3d_insitu_mesh mesh_view(bool high_order) {
  wake3d_insitu_mesh v{};
  v.dim = 2;
  v.nfield = nf;
  v.solver_name = "synthetic";
  v.group = kGroup;
  v.nnode = (nx + 1) * (ny + 1);
  v.xyz = g_mesh.xyz.data();
  v.translation[1] = 0.5;
  v.ncell[1] = nx * ny;
  v.conn[1] = g_mesh.conn.data();
  if (high_order) {
    v.soln = g_mesh.soln_ho.data();
    v.iblank_cell = g_mesh.iblank_cell.data();
    v.create_donor_frac = create_donor_frac;
    v.donor_inclusion_test = donor_inclusion_test;
  } else {
    v.soln = g_mesh.soln.data();
    v.iblank = g_mesh.iblank.data();
  }
  return v;
}

void write_file(const fs::path& p, const std::string& text) {
  if (g_rank == 0) {
    std::ofstream(p.string() + ".tmp") << text;
    fs::rename(p.string() + ".tmp", p);
  }
  // the library reads a file only once it is older than one second
  std::this_thread::sleep_for(std::chrono::milliseconds(1200));
  MPI_Barrier(MPI_COMM_WORLD);
}

bool has(const fs::path& p) { return fs::exists(p); }

/** Calls f(x, y) at every point of every domain of an extract. */
template <class F>
int each_point(const fs::path& root, F&& f) {
  conduit::Node mesh;
  conduit::relay::io::blueprint::read_mesh(root.string(), mesh);
  int n = 0;
  for (conduit::index_t d = 0; d < mesh.number_of_children(); ++d) {
    const auto& v = mesh.child(d)["coordsets/coords/values"];
    const conduit::float64_array x = v["x"].value(), y = v["y"].value();
    for (conduit::index_t i = 0; i < x.number_of_elements(); ++i, ++n) f(x[i], y[i]);
  }
  return n;
}

}  // namespace

int main(int argc, char** argv) {
  MPI_Init(&argc, &argv);
  int size = 1;
  MPI_Comm_rank(MPI_COMM_WORLD, &g_rank);
  MPI_Comm_size(MPI_COMM_WORLD, &size);
  const fs::path dir = fs::absolute(argc > 1 ? argv[1] : "insitu_lib_test");
  if (g_rank == 0) {
    fs::remove_all(dir);
    fs::create_directories(dir);
  }
  MPI_Barrier(MPI_COMM_WORLD);
  build_mesh(g_rank);
  const fs::path input = dir / "input.insitu";
  const fs::path out = dir / "viz";

  write_file(input,
             "output_directory: viz\n"
             "variables: density pressure mach velocity iblank group rank\n"
             "geometry: volume\nlabel: field\nfrequency: 1\noutput: extract image\nimage_variable: density\n"
             "geometry: box\nlabel: clip\nlo: 0.25 0.6\nhi: 0.75 1.2\nfrequency: 2\n"
             "geometry: threshold\nlabel: fast\nvariable: mach\nrange: 0.45 1\nfrequency: 1\n"
             "geometry: isosurface\nlabel: rho\nvariable: density\nvalues: 1.05\nfrequency: 1\n"
             "geometry: sphere\nlabel: disk\ncenter: 0.5 1.0\nradius: 0.3\nkeep: outside\nfrequency: 1\n"
             "geometry: volume\nlabel: vort\nvariables: vorticity qcriterion\nfrequency: 1\n"
             // a contour value outside the field: nothing to write, the others still run
             "geometry: isosurface\nlabel: nothing\nvariable: density\nvalues: 5\nfrequency: 1\n");

  CHECK(wake3d_insitu_abi_version() == WAKE3D_INSITU_ABI_VERSION);
  CHECK(wake3d_insitu_initialize(static_cast<int>(MPI_Comm_c2f(MPI_COMM_WORLD)), input.c_str()) == 0);

  // low order
  auto lo = mesh_view(false);
  CHECK(wake3d_insitu_set_mesh(&lo) == 0);
  CHECK(wake3d_insitu_execute(0, 0) == 0);
  CHECK(wake3d_insitu_execute(1, 0) == 0);
  MPI_Barrier(MPI_COMM_WORLD);
  if (g_rank == 0) {
    CHECK(has(out / "field" / "field.cycle_000000.root"));
    CHECK(has(out / "field" / "field_000001.png"));
    CHECK(has(out / "clip" / "clip.cycle_000000.root"));
    CHECK(!has(out / "clip" / "clip.cycle_000001.root"));  // every 2 steps
    for (const char* g : {"fast", "rho", "disk", "vort"}) {
      CHECK(has(out / g / (std::string(g) + ".cycle_000001.root")));
    }
    // box: keep inside [0.25, 0.75] x [0.6, 1.2] (y translated by 0.5)
    const double eps = 1e-9;
    const int nbox = each_point(out / "clip" / "clip.cycle_000000.root", [&](double x, double y) {
      CHECK(x >= 0.25 - eps && x <= 0.75 + eps && y >= 0.6 - eps && y <= 1.2 + eps);
    });
    CHECK(nbox > 0);
    // circle around (0.5, 1.0), radius 0.3: keep outside. The cut points lie
    // slightly inside: the clip interpolates the quadratic implicit function
    // linearly along the cell edges (h = 0.125 here)
    const int ndisk = each_point(out / "disk" / "disk.cycle_000001.root", [&](double x, double y) {
      CHECK(std::hypot(x - 0.5, y - 1.0) >= 0.3 - 0.02);
    });
    CHECK(ndisk > 0);
    // group and rank: per cell; every domain's cells lie in its rank's strip
    // x in [rank, rank + 1] (the domain ids of the files are renumbered)
    conduit::Node mesh;
    conduit::relay::io::blueprint::read_mesh((out / "field" / "field.cycle_000000.root").string(), mesh);
    std::set<int> ranks;
    for (conduit::index_t d = 0; d < mesh.number_of_children(); ++d) {
      const auto& dom = mesh.child(d);
      const conduit::Node g = dom["fields/group/values"], r = dom["fields/rank/values"];
      const conduit::int32_array ga = g.value(), ra = r.value();
      CHECK(ga.number_of_elements() > 0);
      for (conduit::index_t i = 0; i < ga.number_of_elements(); ++i) CHECK(ga[i] == kGroup && ra[i] == ra[0]);
      ranks.insert(ra[0]);
      const conduit::float64_array x = dom["coordsets/coords/values/x"].value();
      for (conduit::index_t i = 0; i < x.number_of_elements(); ++i) CHECK(x[i] >= ra[0] - 1e-9 && x[i] <= ra[0] + 1 + 1e-9);
    }
    CHECK(static_cast<int>(ranks.size()) == size);
  }

  // high order (p = 1 cells, refined 2x2)
  write_file(input,
             "output_directory: viz\nhigh_order_refinement: 2\n"
             "variables: density pressure mach iblank\n"
             "geometry: volume\nlabel: ho\nfrequency: 1\noutput: extract image\nimage_variable: pressure\n");
  auto hi = mesh_view(true);
  CHECK(wake3d_insitu_set_mesh(&hi) == 0);
  CHECK(wake3d_insitu_execute(2, 0) == 0);
  MPI_Barrier(MPI_COMM_WORLD);
  if (g_rank == 0) {
    CHECK(has(out / "ho" / "ho.cycle_000002.root"));
    CHECK(has(out / "ho" / "ho_000002.png"));
    CHECK(!has(out / "field" / "field.cycle_000002.root"));  // no longer in the file
  }

  // a bad edit: reported, the previous settings are kept
  write_file(input, "geometry: volume\nlabel: ho\nfrequncy: 1\n");
  CHECK(wake3d_insitu_execute(3, 0) == 0);
  MPI_Barrier(MPI_COMM_WORLD);
  if (g_rank == 0) CHECK(has(out / "ho" / "ho.cycle_000003.root"));

  // the file removed: the settings stay
  if (g_rank == 0) fs::remove(input);
  MPI_Barrier(MPI_COMM_WORLD);
  CHECK(wake3d_insitu_execute(4, 1) == 0);
  MPI_Barrier(MPI_COMM_WORLD);
  if (g_rank == 0) CHECK(has(out / "ho" / "ho.cycle_000004.root"));

  wake3d_insitu_finalize();
  int failures = g_failures;
  MPI_Allreduce(MPI_IN_PLACE, &failures, 1, MPI_INT, MPI_SUM, MPI_COMM_WORLD);
  if (g_rank == 0) std::printf(failures ? "in-situ library tests FAILED\n" : "all in-situ library tests passed (%d ranks)\n", size);
  MPI_Finalize();
  return failures ? 1 : 0;
}
