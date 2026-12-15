/**
 * \file   fake_solver.cpp
 * \brief  A stand-in solver library for driver tests of sliding interfaces.
 *
 * Each group reads fake_solver.input in its directory and builds one of:
 *   background  a Cartesian block [-2,2]^3, 24^3 cells, split in x over the ranks
 *   blade       the upper half (z >= 0) of a cubed-sphere shell (wall r = 0.5,
 *               overset boundary r = 1.2), 16 cells per cube face, 8 radial
 *   hub         the lower half, 20 cells per cube face
 * The halves reach `rows` cell rows past z = 0 (0: they abut). Their cut edges
 * are sliding boundary 1. Every unsteady update spins both halves about x by
 * `spin` radians and pitches the blade about its own z axis to
 * pitch_amplitude * sin(2 * spin angle).
 *
 * The solution has 5 fields: field 0 is linear in x (exact at every receptor),
 * field 1 adds this group's offset (background 0, blade 100, hub 200), so a
 * receptor shows which group served it. Each update first checks the values
 * the driver's data update brought (receptors exact; band receptors served by
 * the other half only; background cut inside the sphere; no holes in the
 * halves; interface nodes receptors in overlap mode, field nodes when abutting),
 * With `turbulence <model>` a half also has two turbulence variables (and a third
 * stored value the exchange must leave alone): variable 0 is linear in x and
 * variable 1 adds the group's offset, as fields 0 and 1. `turbulence_expect` says
 * what its receptors must hold: `exchange` (accepted from the other half, the
 * prescribed values 7 8 from the background), `prescribed` (no donor runs the
 * model: 7 8, unless values of its own come back through the donor's receptors) or `own` (nothing accepted).
 *
 * With `overset_coupling` in the driver's input (exchange of samples in time) the rows
 * of every sample are checked as well, linear in x and different from each other, and
 * the calls: `window_repeat 0|1` says whether this group repeats its steps.
 *
 * The step then moves the mesh and resets the solution. driver_interface_shutdown
 * reports and aborts the run if any check failed.
 */
#include <mpi.h>

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdio>
#include <fstream>
#include <string>
#include <utility>
#include <vector>

namespace {

constexpr double kPi = 3.14159265358979323846;
constexpr double kWall = 0.5, kOuter = 1.2;
constexpr int kNfield = 5, kNr = 8, kTurbStride = 3;
constexpr double kPrescribed[2] = {7, 8}, kUntouched = -5;
enum Kind { Background, Blade, Hub };

struct State {
  MPI_Comm comm = MPI_COMM_NULL;
  int rank = 0, size = 1;
  Kind kind = Background;
  bool overlap = true;
  int rows = 1;
  double spin = 0.3, pitchAmplitude = 30 * kPi / 180;
  int step = 0;

  int turbModel = 0;
  std::string turbExpect = "own";
  std::vector<double> x0, xyz, soln, turb;
  std::vector<int> hex, iblank, wall, outer, sliding, layer, row;
  int failures = 0, checkedSteps = 0;

  int nsamples = 0, expectRepeat = 1;  // coupling in time
  int restored = 0, expectRestored = 0;  // earlier solutions after a restart: this solver's, all solvers'
  bool repeat = false, repeating = false;
  int ends = 0, repeats = 0, samplesChecked = 0;
  long long blendedReceptors = 0;  ///< receptor checks with older rows blended (chained stencils)
  std::vector<double> xStart, samples;
  double worstError = 0;
  long long bandChecked = 0;
} S;

double field(const double* x) { return x[0] + 2 * x[1] + 3 * x[2]; }
double offset() { return S.kind == Blade ? 100.0 : S.kind == Hub ? 200.0 : 0.0; }

double hexVolume(const std::vector<double>& x, const int* c) {
  const double* p0 = &x[3 * (c[0] - 1)];
  double e[3][3];
  const int other[3] = {1, 3, 4};
  for (int k = 0; k < 3; k++)
    for (int d = 0; d < 3; d++) e[k][d] = x[3 * (c[other[k]] - 1) + d] - p0[d];
  return e[0][0] * (e[1][1] * e[2][2] - e[1][2] * e[2][1]) - e[0][1] * (e[1][0] * e[2][2] - e[1][2] * e[2][0]) +
         e[0][2] * (e[1][0] * e[2][1] - e[1][1] * e[2][0]);
}

void buildBackground() {
  const int n = 24, i0 = (S.rank * n) / S.size, i1 = ((S.rank + 1) * n) / S.size, ni = i1 - i0;
  auto id = [&](int i, int j, int k) { return 1 + (i - i0) + (ni + 1) * (j + (n + 1) * k); };
  for (int k = 0; k <= n; k++)
    for (int j = 0; j <= n; j++)
      for (int i = i0; i <= i1; i++) {
        S.x0.push_back(-2 + 4.0 * i / n);
        S.x0.push_back(-2 + 4.0 * j / n);
        S.x0.push_back(-2 + 4.0 * k / n);
        S.layer.push_back(-1);
        S.row.push_back(0);
      }
  for (int k = 0; k < n; k++)
    for (int j = 0; j < n; j++)
      for (int i = i0; i < i1; i++) {
        const int c[8] = {id(i, j, k),     id(i + 1, j, k),     id(i + 1, j + 1, k),     id(i, j + 1, k),
                          id(i, j, k + 1), id(i + 1, j, k + 1), id(i + 1, j + 1, k + 1), id(i, j + 1, k + 1)};
        S.hex.insert(S.hex.end(), c, c + 8);
      }
}

/** Cube faces of one half (0 the cap, 1..4 the sides), face f on rank f % size. */
void buildHalf(bool upper, int nu) {
  const double db = 2.0 / nu;
  for (int f = 0; f < 5; f++) {
    if (f % S.size != S.rank) continue;
    double nrm[3] = {0, 0, 0}, ta[3] = {0, 0, 0}, tb[3] = {0, 0, 0};
    double b0 = -1, b1 = 1;
    int nb = nu;
    if (f == 0) {
      nrm[2] = upper ? 1 : -1;
      ta[0] = 1, tb[1] = 1;
    } else {
      nrm[0] = std::round(std::cos(kPi / 2 * (f - 1)));
      nrm[1] = std::round(std::sin(kPi / 2 * (f - 1)));
      ta[0] = -nrm[1], ta[1] = nrm[0], tb[2] = 1;
      nb = nu / 2 + S.rows;
      if (upper) b0 = -S.rows * db;
      else b1 = S.rows * db;
    }
    const int base = static_cast<int>(S.x0.size() / 3);
    auto id = [&](int i, int j, int k) { return base + 1 + i + (nu + 1) * (j + (nb + 1) * k); };
    for (int k = 0; k <= kNr; k++)
      for (int j = 0; j <= nb; j++)
        for (int i = 0; i <= nu; i++) {
          const double a = -1 + 2.0 * i / nu, b = b0 + (b1 - b0) * j / nb;
          double c[3];
          for (int d = 0; d < 3; d++) c[d] = nrm[d] + a * ta[d] + b * tb[d];
          const double len = std::sqrt(c[0] * c[0] + c[1] * c[1] + c[2] * c[2]);
          const double r = kWall + (kOuter - kWall) * k / kNr;
          for (int d = 0; d < 3; d++) S.x0.push_back(r * c[d] / len);
          const int node = id(i, j, k);
          if (k == 0) S.wall.push_back(node);
          if (k == kNr) S.outer.push_back(node);
          const bool cut = f > 0 && (upper ? j == 0 : j == nb);
          if (cut) S.sliding.push_back(node);
          S.layer.push_back(k);
          S.row.push_back(cut ? 1 : 0);
        }
    for (int k = 0; k < kNr; k++)
      for (int j = 0; j < nb; j++)
        for (int i = 0; i < nu; i++) {
          int c[8] = {id(i, j, k),     id(i + 1, j, k),     id(i + 1, j + 1, k),     id(i, j + 1, k),
                      id(i, j, k + 1), id(i + 1, j, k + 1), id(i + 1, j + 1, k + 1), id(i, j + 1, k + 1)};
          if (hexVolume(S.x0, c) < 0) {
            std::swap(c[1], c[3]);
            std::swap(c[5], c[7]);
          }
          S.hex.insert(S.hex.end(), c, c + 8);
        }
  }
}

void move() {
  const double spin = S.spin * S.step;
  const double pitch = S.kind == Blade ? S.pitchAmplitude * std::sin(2 * spin) : 0.0;
  const double cs = std::cos(spin), ss = std::sin(spin), cp = std::cos(pitch), sp = std::sin(pitch);
  const size_t n = S.x0.size() / 3;
  for (size_t i = 0; i < n; i++) {
    const double* p = &S.x0[3 * i];
    double* x = &S.xyz[3 * i];
    if (S.kind == Background) {
      x[0] = p[0], x[1] = p[1], x[2] = p[2];
      continue;
    }
    const double qx = cp * p[0] - sp * p[1], qy = sp * p[0] + cp * p[1];
    x[0] = qx;
    x[1] = cs * qy - ss * p[2];
    x[2] = ss * qy + cs * p[2];
  }
}

void resetSolution() {
  const size_t n = S.xyz.size() / 3;
  for (size_t i = 0; i < n; i++) {
    double* q = &S.soln[kNfield * i];
    q[0] = field(&S.xyz[3 * i]);
    q[1] = q[0] + offset();
    for (int k = 2; k < kNfield; k++) q[k] = 1.0;
    if (S.turbModel) {
      S.turb[kTurbStride * i] = q[0];
      S.turb[kTurbStride * i + 1] = q[1];
      S.turb[kTurbStride * i + 2] = kUntouched;
    }
  }
}

/** The turbulence variables after the driver's data update. */
void checkTurbulence() {
  const size_t n = S.xyz.size() / 3;
  long long bad[3] = {}, count[2] = {};  // bad: field node or third value changed, receptor, nothing to check
  for (size_t i = 0; i < n; i++) {
    const double f = field(&S.xyz[3 * i]);
    const double* t = &S.turb[kTurbStride * i];
    const bool own = std::fabs(t[0] - f) < 1e-9 && std::fabs(t[1] - f - offset()) < 1e-9;
    if (t[2] != kUntouched || (S.iblank[i] != -1 && !own)) bad[0]++;
    if (S.iblank[i] != -1) continue;
    const bool prescribed = t[0] == kPrescribed[0] && t[1] == kPrescribed[1];
    if (S.turbExpect == "own") {
      if (!own) bad[1]++;
    } else if (S.turbExpect == "prescribed") {
      // or this half's own variables, back through receptors of the other half
      // in the donor cell: their difference is then exactly this half's offset
      // (at step 0 nodes of the halves coincide, and a value can come back unchanged)
      if (prescribed) count[0]++;
      else if (std::fabs(t[1] - t[0] - offset()) < 1e-9 && (!own || S.step == 0)) count[1]++;
      else bad[1]++;
    } else {
      const double from = S.soln[kNfield * i + 1] - f;  // who served the flow solution
      if (from < 1e-6) {  // the background
        count[0]++;
        if (!prescribed) bad[1]++;
      } else if (S.row[i] && S.layer[i] + 3 <= kNr) {
        count[1]++;
        if (std::fabs(t[0] - f) > 1e-9 || own) bad[1]++;
      }
    }
  }
  MPI_Allreduce(MPI_IN_PLACE, bad, 3, MPI_LONG_LONG, MPI_SUM, S.comm);
  MPI_Allreduce(MPI_IN_PLACE, count, 2, MPI_LONG_LONG, MPI_SUM, S.comm);
  if (S.turbExpect == "exchange" && (count[0] == 0 || count[1] == 0)) bad[2] = 1;
  if (S.turbExpect == "prescribed" && count[0] == 0) bad[2] = 1;
  const char* what[3] = {"turbulence values changed that are not receptors'", "receptors with wrong turbulence values",
                         "turbulence exchange not exercised"};
  for (int c = 0; c < 3; c++)
    if (bad[c]) {
      S.failures++;
      if (S.rank == 0) std::printf("fake solver %d: step %d: FAILED: %lld %s\n", S.kind, S.step, bad[c], what[c]);
    }
  if (S.rank == 0)
    std::printf("fake solver %d: step %d: turbulence (%s) %lld receptors prescribed, %lld from a donor\n",
                S.kind, S.step, S.turbExpect.c_str(), count[0], count[1]);
}

/** The checks of one step, on the values the driver's data update brought. */
/** Value k of a row of the samples in time, at the place of the exchange. */
double sampleValue(const double* x, int end, int row, int k) {
  return field(x) + (k == 1 ? offset() : 100.0 * k) + 1000 * row + 50000 * end;
}

void checkSamples(int end, int nvar, int ns) {
  // Rows come in three sets (q, c, d) of ns time levels, the newest first. Every
  // receptor gets the donors' rows exactly, except where a donor stencil holds receptor
  // nodes that the receiving mesh filled itself (chained stencils): TIOGA gives those
  // nodes' newest level in every level (tioga_dataupdate_levels_), so an older row is a
  // blend of the exact row and the newest one, by the weight w of those nodes, which is
  // the same for every older row and every value of the receptor.
  const int rows = ns * 3;
  long long bad = 0;
  std::vector<long long> received(rows, 0);  // value 1 has the group's offset: another one's came
  for (size_t i = 0; i < S.iblank.size(); i++) {
    if (S.iblank[i] != -1) continue;
    const double* x = &S.xStart[3 * i];
    double w = -1;  // the blend weight of this receptor (-1: none yet)
    for (int r = 0; r < rows; r++)
      for (int k = 0; k < nvar; k++) {
        const double got = S.samples[(i * rows + r) * nvar + k], want = sampleValue(x, end, r, k);
        const bool own = std::fabs(got - want) < 1e-7;
        if (k == 1) {
          received[r] += !own;
          continue;
        }
        if (own) {
          if (r % ns != 0 && w > 1e-9) bad++;  // exact here, blended elsewhere
          if (r % ns != 0 && w < 0) w = 0;
          continue;
        }
        if (r % ns == 0) {  // the newest row is always exact
          bad++;
          continue;
        }
        const double newest = sampleValue(x, end, r - r % ns, k);
        const double wk = (want - got) / (want - newest);
        if (w < 0) w = wk;
        if (wk < -1e-9 || wk > 1 + 1e-9 || std::fabs(wk - w) > 1e-7) bad++;
      }
    if (w > 1e-9) S.blendedReceptors++;
  }
  MPI_Allreduce(MPI_IN_PLACE, received.data(), rows, MPI_LONG_LONG, MPI_SUM, S.comm);
  for (long long n : received) bad += n == 0;
  MPI_Allreduce(MPI_IN_PLACE, &bad, 1, MPI_LONG_LONG, MPI_MAX, S.comm);
  if (bad) {
    S.failures++;
    if (S.rank == 0) std::printf("fake solver %d: step %d: FAILED: %lld wrong samples (end %d)\n", S.kind, S.step, bad, end);
  }
  S.samplesChecked++;
}

void check() {
  const size_t n = S.xyz.size() / 3;
  long long bad[6] = {};  // inexact, band from the wrong group, uncut inside, holes in a half, interface iblank, receptors
  double err = 0;
  long long band = 0;
  for (size_t i = 0; i < n; i++) {
    const double* x = &S.xyz[3 * i];
    const double* q = &S.soln[kNfield * i];
    const int ib = S.iblank[i];
    if (ib == -1) {
      bad[5]++;
      const double e = std::fabs(q[0] - field(x));
      err = std::max(err, e);
      if (e > 1e-9) bad[0]++;
      const int k = S.layer[i];
      if (S.kind != Background && S.row[i] && k >= 1 && k + 3 <= kNr) {
        band++;
        // band receptors come from the other half (chains between the two
        // halves mix their offsets, never the background's 0)
        const double from = q[1] - field(x);
        if (from < 100 - 1e-6 || from > 200 + 1e-6) bad[1]++;
      }
    }
    if (S.kind == Background) {
      if (std::sqrt(x[0] * x[0] + x[1] * x[1] + x[2] * x[2]) < 0.9 * kWall && ib != 0) bad[2]++;
      continue;
    }
    if (ib == 0) bad[3]++;
    const int k = S.layer[i];
    if (S.row[i] && k >= 1 && k + 1 < kNr) {
      if (S.overlap ? ib != -1 : ib != 1) bad[4]++;
    }
  }
  MPI_Allreduce(MPI_IN_PLACE, bad, 6, MPI_LONG_LONG, MPI_SUM, S.comm);
  MPI_Allreduce(MPI_IN_PLACE, &err, 1, MPI_DOUBLE, MPI_MAX, S.comm);
  MPI_Allreduce(MPI_IN_PLACE, &band, 1, MPI_LONG_LONG, MPI_SUM, S.comm);
  const char* what[5] = {"inexact receptors", "band receptors served from outside the other half",
                         "background nodes inside the wall not cut", "holes in a half",
                         "interface nodes with the wrong iblank"};
  for (int c = 0; c < 5; c++)
    if (bad[c]) {
      S.failures++;
      if (S.rank == 0) std::printf("fake solver %d: step %d: FAILED: %lld %s\n", S.kind, S.step, bad[c], what[c]);
    }
  if (S.kind != Background && S.overlap && band == 0) {
    S.failures++;
    if (S.rank == 0) std::printf("fake solver %d: step %d: FAILED: no band receptors\n", S.kind, S.step);
  }
  S.worstError = std::max(S.worstError, err);
  S.bandChecked += band;
  S.checkedSteps++;
  if (S.rank == 0)
    std::printf("fake solver %d: step %d: %lld receptors (%lld band), max error %.2e\n", S.kind, S.step, bad[5], band,
                err);
}

}  // namespace

extern "C" {

void driver_interface_initialize_group_mpi(MPI_Fint* comm) {
  S.comm = MPI_Comm_f2c(*comm);
  MPI_Comm_rank(S.comm, &S.rank);
  MPI_Comm_size(S.comm, &S.size);
}

void driver_interface_initialize() {
  std::ifstream in("fake_solver.input");
  std::string key, kind = "background", mode = "overlap";
  while (in >> key) {
    if (key == "kind") in >> kind;
    else if (key == "mode") in >> mode;
    else if (key == "rows") in >> S.rows;
    else if (key == "turbulence") in >> S.turbModel;
    else if (key == "turbulence_expect") in >> S.turbExpect;
    else if (key == "spin") in >> S.spin;
    else if (key == "window_repeat") in >> S.expectRepeat;
    else if (key == "restored") in >> S.restored >> S.expectRestored;
    else if (key == "pitch_amplitude_deg") {
      in >> S.pitchAmplitude;
      S.pitchAmplitude *= kPi / 180;
    }
  }
  S.kind = kind == "blade" ? Blade : kind == "hub" ? Hub : Background;
  S.overlap = mode == "overlap";
  if (S.kind == Background) buildBackground();
  else buildHalf(S.kind == Blade, S.kind == Blade ? 16 : 20);
  const size_t n = S.x0.size() / 3;
  S.xyz.assign(3 * n, 0.0);
  S.soln.assign(kNfield * n, 0.0);
  if (S.turbModel) S.turb.assign(kTurbStride * n, 0.0);
  S.iblank.assign(n, 1);
  move();
  resetSolution();
}

void driver_interface_steady_update(int*) {}

void driver_interface_set_time_samples(int* nsamples, int* repeat) {
  S.nsamples = *nsamples;
  S.repeat = *repeat != 0;
}

void driver_interface_get_time_samples(int* nsamples) { *nsamples = S.restored; }

void driver_interface_send_samples(int* end, int* nvar, int* nsamples, double** q) {
  if (!*end) S.xStart = S.xyz;
  const int rows = *nsamples * 3;
  S.samples.resize(S.iblank.size() * rows * *nvar);
  for (size_t i = 0; i < S.iblank.size(); i++)
    for (int r = 0; r < rows; r++)
      for (int k = 0; k < *nvar; k++) S.samples[(i * rows + r) * *nvar + k] = sampleValue(&S.xStart[3 * i], *end, r, k);
  *q = S.samples.data();
}

void driver_interface_receive_samples(int* end, int* nvar, int* nsamples, int* nvalid) {
  if (*nsamples != (*end ? 1 : S.nsamples) || *nvalid != std::min(*end ? 1 : S.step + 1 + S.expectRestored, *nsamples)) {
    S.failures++;
    if (S.rank == 0) std::printf("fake solver %d: step %d: FAILED: %d samples, %d valid\n", S.kind, S.step, *nsamples, *nvalid);
  }
  checkSamples(*end, *nvar, *nsamples);
  if (*end) {
    S.ends++;
    return;
  }
  const int rows = *nsamples * 3;  // the newest is the solution
  for (size_t i = 0; i < S.iblank.size(); i++)
    if (S.iblank[i] == -1)
      for (int k = 0; k < 2; k++) S.soln[kNfield * i + k] = S.samples[i * rows * *nvar + k];
}

void driver_interface_repeat_window() { S.repeating = true; }

void driver_interface_unsteady_update(int*) {
  if (S.repeating) {
    S.repeating = false;
    S.repeats++;
    return;
  }
  check();
  if (S.turbModel) checkTurbulence();
  S.step++;
  move();
  resetSolution();
}

void driver_interface_output_solution(int*) {}

void driver_interface_get_mesh(int* body_tag, int* dim, int* nnode, int* nwbc, int* nobc, int* ntypes) {
  *body_tag = 1;
  *dim = 3;
  *nnode = static_cast<int>(S.xyz.size() / 3);
  *nwbc = static_cast<int>(S.wall.size());
  *nobc = static_cast<int>(S.outer.size());
  *ntypes = 1;
}

void driver_interface_get_cells(int*, int* nv, int* ncell, int** conn) {
  *nv = 8;
  *ncell = static_cast<int>(S.hex.size() / 8);
  *conn = S.hex.data();
}

void driver_interface_get_pointers(double** soln, double** xgeom, int** iblank, int** iwbc, int** iobc,
                                   int** iblank_cell, void** a, void** b, void** c, void** d, void** e) {
  *soln = S.soln.data();
  *xgeom = S.xyz.data();
  *iblank = S.iblank.data();
  *iwbc = S.wall.data();
  *iobc = S.outer.data();
  *iblank_cell = nullptr;
  *a = *b = *c = *d = *e = nullptr;
}

void driver_interface_get_turb_data(int* nvar, int* stride, int* model, double** values) {
  *nvar = S.turbModel ? 2 : 0;
  *stride = kTurbStride;
  *model = S.turbModel;
  *values = S.turbModel ? S.turb.data() : nullptr;
}

void driver_interface_get_sliding_count(int* nsets) { *nsets = S.kind == Background ? 0 : 1; }

void driver_interface_get_sliding_nodes(int*, int* id, int* nnodes, int** nodes) {
  *id = 1;
  *nnodes = static_cast<int>(S.sliding.size());
  *nodes = S.sliding.data();
}

void driver_interface_shutdown() {
  if (S.nsamples && (S.ends != (S.repeat ? S.checkedSteps : 0) || S.repeats != S.ends * S.expectRepeat ||
                     S.samplesChecked != S.checkedSteps + S.ends)) {
    S.failures++;
    if (S.rank == 0) std::printf("fake solver %d: FAILED: %d exchanges at the end of %d steps, %d repeated\n", S.kind, S.ends, S.checkedSteps, S.repeats);
  }
  int failures = S.failures;
  MPI_Allreduce(MPI_IN_PLACE, &failures, 1, MPI_INT, MPI_MAX, S.comm);
  long long blended = S.blendedReceptors;
  MPI_Allreduce(MPI_IN_PLACE, &blended, 1, MPI_LONG_LONG, MPI_SUM, S.comm);
  if (S.rank == 0)
    std::printf("fake solver %d: %d steps checked, %lld band receptor checks, max error %.2e, %lld receptor samples "
                "blended (chained stencils): %s\n",
                S.kind, S.checkedSteps, S.bandChecked, S.worstError, blended,
                failures || S.checkedSteps == 0 ? "FAILED" : "OK");
  std::fflush(stdout);
  if (failures || S.checkedSteps == 0) MPI_Abort(MPI_COMM_WORLD, 3);
}

}  // extern "C"
