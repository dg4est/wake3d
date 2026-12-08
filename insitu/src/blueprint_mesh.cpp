#include "blueprint_mesh.hpp"

#include <algorithm>
#include <array>
#include <cmath>

namespace wake3d::insitu {
namespace {

constexpr int kQuad = 1, kHex = 5;  // cell types (0 tri, 1 quad, 2 tet, 3 pyramid, 4 prism, 5 hex)
constexpr int kNodes[6] = {3, 4, 4, 5, 6, 8};
constexpr const char* kShape[6] = {"tri", "quad", "tet", "pyramid", "wedge", "hex"};
// VTK cell type ids, as Blueprint mixed topologies use them in shape_map
constexpr int kVtkId[6] = {5, 9, 10, 14, 13, 12};

/** Natural coordinates of the vertices (VTK/CGNS order) of each cell type. */
const double* vertex_rst(int type) {
  static const double tri[] = {-1, -1, 0, 1, -1, 0, -1, 1, 0};
  static const double quad[] = {-1, -1, 0, 1, -1, 0, 1, 1, 0, -1, 1, 0};
  static const double tet[] = {-1, -1, -1, 1, -1, -1, -1, 1, -1, -1, -1, 1};
  static const double pyr[] = {-1, -1, -1, 1, -1, -1, 1, 1, -1, -1, 1, -1, 0, 0, 1};
  static const double prism[] = {-1, -1, -1, 1, -1, -1, -1, 1, -1, -1, -1, 1, 1, -1, 1, -1, 1, 1};
  static const double hex[] = {-1, -1, -1, 1, -1, -1, 1, 1, -1, -1, 1, -1,
                               -1, -1, 1,  1, -1, 1,  1, 1, 1,  -1, 1, 1};
  static const double* t[] = {tri, quad, tet, pyr, prism, hex};
  return t[type];
}

/** Bilinear/trilinear weights of the quad/hex vertices at rst. */
void tensor_weights(int type, const double* rst, double* w) {
  const double r = rst[0], s = rst[1], t = rst[2];
  if (type == kQuad) {
    w[0] = 0.25 * (1 - r) * (1 - s);
    w[1] = 0.25 * (1 + r) * (1 - s);
    w[2] = 0.25 * (1 + r) * (1 + s);
    w[3] = 0.25 * (1 - r) * (1 + s);
  } else {
    const double a[8][3] = {{-1, -1, -1}, {1, -1, -1}, {1, 1, -1}, {-1, 1, -1},
                            {-1, -1, 1},  {1, -1, 1},  {1, 1, 1},  {-1, 1, 1}};
    for (int v = 0; v < 8; ++v) w[v] = 0.125 * (1 + a[v][0] * r) * (1 + a[v][1] * s) * (1 + a[v][2] * t);
  }
}

bool refinable(int type) { return type == kQuad || type == kHex; }

}  // namespace

void BlueprintMesh::set_mesh(const wake3d_insitu_mesh& m) {
  m_ = m;
  has_mesh_ = true;
  ho_refinement_ = -1;
  ho_cells_.clear();
  ho_rst_.clear();
  ho_npts_ = 0;
}

void BlueprintMesh::node_point(int type, const int* nodes, const double* rst, double* x) const {
  const int dim = m_.dim;
  x[0] = x[1] = x[2] = 0.0;
  double w[8];
  if (refinable(type)) {
    tensor_weights(type, rst, w);
  } else {  // vertex sampling: rst is a vertex (or the centroid)
    const double* v = vertex_rst(type);
    int hit = -1;
    for (int a = 0; a < kNodes[type] && hit < 0; ++a) {
      bool same = true;
      for (int d = 0; d < dim; ++d) same &= v[3 * a + d] == rst[d];
      if (same) hit = a;
    }
    for (int a = 0; a < kNodes[type]; ++a) w[a] = hit < 0 ? 1.0 / kNodes[type] : (a == hit ? 1.0 : 0.0);
  }
  for (int a = 0; a < kNodes[type]; ++a) {
    const double* p = m_.xyz + static_cast<long>(nodes[a] - 1) * dim;
    for (int d = 0; d < dim; ++d) x[d] += w[a] * p[d];
  }
}

void BlueprintMesh::check_natural_coordinates() {
  // Are the solver's natural coordinates the bilinear/trilinear coordinates
  // of the cell's vertices? Then the samples need no inversion. Checked on a
  // few cells at an interior point; any mismatch: invert every sample.
  ho_invert_ = false;
  if (!m_.donor_inclusion_test) return;
  const double probe[3] = {0.3, -0.55, 0.7};
  int checked = 0;
  for (const auto& c : ho_cells_) {
    if (!refinable(c.type) || checked >= 4) continue;
    const int* nodes = m_.conn[c.type] + static_cast<long>(c.block_cell) * kNodes[c.type];
    double x[3], rst[3] = {0, 0, 0};
    node_point(c.type, nodes, probe, x);
    int cell = c.id, pass = 0;
    m_.donor_inclusion_test(&cell, x, &pass, rst);
    for (int d = 0; d < m_.dim; ++d) {
      if (!pass || std::fabs(rst[d] - probe[d]) > 1e-6) ho_invert_ = true;
    }
    ++checked;
  }
}

void BlueprintMesh::sample_high_order(int refinement) {
  ho_refinement_ = refinement;
  ho_cells_.clear();
  ho_npts_ = 0;
  const int dim = m_.dim;
  int id = 0;
  for (int t = 0; t < 6; ++t) {
    for (int i = 0; i < m_.ncell[t]; ++i) {
      ++id;
      int n = 0;
      if (refinable(t)) {
        n = refinement;
        if (n == 0) {  // the polynomial degree, from the number of modes
          int cell = id, nfrac = 0, index = 0, dimfrac = 0;
          double rst[3] = {0, 0, 0}, x[3] = {0, 0, 0};
          std::vector<double> frac(4096);
          m_.create_donor_frac(&cell, x, &nfrac, &index, frac.data(), rst, &dimfrac);
          n = std::max(1, static_cast<int>(std::lround(std::pow(nfrac, 1.0 / dim))) - 1);
        }
      }
      const long np = n > 0 ? static_cast<long>(std::pow(n + 1, dim)) : kNodes[t];
      ho_cells_.push_back({id, t, i, n, ho_npts_});
      ho_npts_ += np;
    }
  }
  ho_rst_.assign(static_cast<std::size_t>(3 * ho_npts_), 0.0);
  for (const auto& c : ho_cells_) {
    double* r = ho_rst_.data() + 3 * c.first_point;
    if (c.n > 0) {
      const int n = c.n;
      const int nk = dim == 3 ? n + 1 : 1;
      for (int k = 0; k < nk; ++k)
        for (int j = 0; j <= n; ++j)
          for (int i = 0; i <= n; ++i, r += 3) {
            r[0] = -1.0 + 2.0 * i / n;
            r[1] = -1.0 + 2.0 * j / n;
            r[2] = dim == 3 ? -1.0 + 2.0 * k / n : 0.0;
          }
    } else {
      std::copy_n(vertex_rst(c.type), 3 * kNodes[c.type], r);
    }
  }
  check_natural_coordinates();
  if (ho_invert_) {  // the solver's natural coordinates of every sample
    std::vector<double> rst0 = ho_rst_;
    for (const auto& c : ho_cells_) {
      const int* nodes = m_.conn[c.type] + static_cast<long>(c.block_cell) * kNodes[c.type];
      const long np = c.n > 0 ? static_cast<long>(std::pow(c.n + 1, dim)) : kNodes[c.type];
      for (long p = 0; p < np; ++p) {
        const double* r0 = rst0.data() + 3 * (c.first_point + p);
        double x[3], rst[3] = {0, 0, 0};
        node_point(c.type, nodes, r0, x);
        int cell = c.id, pass = 0;
        m_.donor_inclusion_test(&cell, x, &pass, rst);
        if (pass) std::copy_n(rst, dim, ho_rst_.data() + 3 * (c.first_point + p));
      }
    }
  }
}

long BlueprintMesh::build(conduit::Node& out, const Settings& s, const std::set<std::string>& fields, int step,
                          int domain) {
  out.reset();
  const int dim = m_.dim, nf = m_.nfield;
  const bool high = m_.iblank_cell != nullptr;
  x_.clear(), y_.clear(), z_.clear(), q_.clear(), conn_.clear(), shapes_.clear(), sizes_.clear(),
      offsets_.clear(), iblank_.clear();

  auto hidden = [&](int ib) {
    return (s.blanking == Blanking::Hole && ib == 0) || (s.blanking == Blanking::HoleFringe && ib <= 0);
  };
  auto add_cell = [&](int type, const int* nodes0, int ib) {  // 0-based nodes
    shapes_.push_back(kVtkId[type]);
    sizes_.push_back(kNodes[type]);
    offsets_.push_back(static_cast<int>(conn_.size()));
    conn_.insert(conn_.end(), nodes0, nodes0 + kNodes[type]);
    iblank_.push_back(ib);
  };
  std::array<bool, 6> used{};

  long npts = 0;
  const double* q = nullptr;  // nfield per point
  if (!high) {
    npts = m_.nnode;
    q = m_.soln;
    x_.resize(npts), y_.resize(npts), z_.resize(dim == 3 ? npts : 0);
    for (long i = 0; i < npts; ++i) {
      x_[i] = m_.xyz[i * dim] + m_.translation[0];
      y_[i] = m_.xyz[i * dim + 1] + m_.translation[1];
      if (dim == 3) z_[i] = m_.xyz[i * dim + 2] + m_.translation[2];
    }
    for (int t = 0; t < 6; ++t) {
      const int k = kNodes[t];
      for (int c = 0; c < m_.ncell[t]; ++c) {
        const int* nodes = m_.conn[t] + static_cast<long>(c) * k;
        int nodes0[8];
        bool hole = false, fringe = false;  // any hole node: hole cell; else any fringe node: fringe
        for (int a = 0; a < k; ++a) {
          nodes0[a] = nodes[a] - 1;
          if (m_.iblank) {
            hole |= m_.iblank[nodes0[a]] == 0;
            fringe |= m_.iblank[nodes0[a]] < 0;
          }
        }
        const int ib = hole ? 0 : (fringe ? -1 : 1);
        if (hidden(ib)) continue;
        add_cell(t, nodes0, ib);
        used[t] = true;
      }
    }
  } else {
    const int refinement = s.high_order_refinement;
    if (refinement != ho_refinement_) sample_high_order(refinement);
    // samples of the cells shown
    std::vector<double> frac(4096);
    for (const auto& c : ho_cells_) {
      const int ib = m_.iblank_cell[c.id - 1];
      if (hidden(ib)) continue;
      const int* nodes = m_.conn[c.type] + static_cast<long>(c.block_cell) * kNodes[c.type];
      const long np = c.n > 0 ? static_cast<long>(std::pow(c.n + 1, dim)) : kNodes[c.type];
      const long base = static_cast<long>(x_.size());
      for (long p = 0; p < np; ++p) {
        const double* rst0 = ho_rst_.data() + 3 * (c.first_point + p);
        double x[3], rst[3] = {rst0[0], rst0[1], rst0[2]};
        // the position: the uniform sample point of the vertex map (rst is the
        // solver's natural coordinates of it, which differ when ho_invert_)
        double ruv[3] = {rst0[0], rst0[1], rst0[2]};
        if (ho_invert_ && c.n > 0) {  // the uniform sample point of the vertex map
          const int n = c.n;
          const long ii = p % (n + 1), jj = (p / (n + 1)) % (n + 1), kk = p / ((n + 1) * (n + 1));
          ruv[0] = -1.0 + 2.0 * static_cast<double>(ii) / n;
          ruv[1] = -1.0 + 2.0 * static_cast<double>(jj) / n;
          ruv[2] = dim == 3 ? -1.0 + 2.0 * static_cast<double>(kk) / n : 0.0;
        } else if (ho_invert_) {
          std::copy_n(vertex_rst(c.type) + 3 * p, 3, ruv);
        }
        node_point(c.type, nodes, ruv, x);
        x_.push_back(x[0] + m_.translation[0]);
        y_.push_back(x[1] + m_.translation[1]);
        if (dim == 3) z_.push_back(x[2] + m_.translation[2]);
        int cell = c.id, nfrac = 0, index = 0, dimfrac = 0;
        m_.create_donor_frac(&cell, x, &nfrac, &index, frac.data(), rst, &dimfrac);
        const double* a = m_.soln + (index - 1);
        for (int f = 0; f < nf; ++f) {
          double v = 0.0;
          for (int k = 0; k < nfrac; ++k) v += frac[k] * a[static_cast<long>(k) * nf + f];
          q_.push_back(v);
        }
      }
      if (c.n > 0) {  // sub-cells
        const int n = c.n, n1 = n + 1;
        const int type = dim == 3 ? kHex : kQuad;
        const int nk = dim == 3 ? n : 1;
        for (int k = 0; k < nk; ++k)
          for (int j = 0; j < n; ++j)
            for (int i = 0; i < n; ++i) {
              auto P = [&](int a, int b, int e) { return static_cast<int>(base + (e * n1 + b) * n1 + a); };
              int v[8] = {P(i, j, k), P(i + 1, j, k), P(i + 1, j + 1, k), P(i, j + 1, k),
                          P(i, j, k + 1), P(i + 1, j, k + 1), P(i + 1, j + 1, k + 1), P(i, j + 1, k + 1)};
              add_cell(type, v, ib);
              used[type] = true;
            }
      } else {
        int v[8];
        for (int a = 0; a < kNodes[c.type]; ++a) v[a] = static_cast<int>(base + a);
        add_cell(c.type, v, ib);
        used[c.type] = true;
      }
    }
    npts = static_cast<long>(x_.size());
    q = q_.data();
  }

  const long ncell = static_cast<long>(shapes_.size());
  if (ncell == 0) return 0;

  out["state/domain_id"] = domain;
  out["state/cycle"] = step;
  out["state/time"] = static_cast<double>(step);

  auto& cs = out["coordsets/coords"];
  cs["type"] = "explicit";
  cs["values/x"].set_external(x_);
  cs["values/y"].set_external(y_);
  if (dim == 3) cs["values/z"].set_external(z_);

  auto& topo = out["topologies/mesh"];
  topo["type"] = "unstructured";
  topo["coordset"] = "coords";
  const int ntypes = static_cast<int>(std::count(used.begin(), used.end(), true));
  if (ntypes == 1) {
    const int t = static_cast<int>(std::find(used.begin(), used.end(), true) - used.begin());
    topo["elements/shape"] = kShape[t];
    topo["elements/connectivity"].set_external(conn_);
  } else {
    topo["elements/shape"] = "mixed";
    for (int t = 0; t < 6; ++t) {
      if (used[t]) topo["elements/shape_map"][kShape[t]] = kVtkId[t];
    }
    topo["elements/shapes"].set_external(shapes_);
    topo["elements/sizes"].set_external(sizes_);
    topo["elements/offsets"].set_external(offsets_);
    topo["elements/connectivity"].set_external(conn_);
  }

  // fields
  copies_.clear();
  auto strided = [&](conduit::Node& n, int f) {
    auto& c = copies_.emplace_back(static_cast<std::size_t>(npts));
    for (long i = 0; i < npts; ++i) c[i] = q[i * nf + f];
    n.set_external(c);
  };
  auto field = [&](const std::string& name) -> conduit::Node& {
    auto& n = out["fields/" + name];
    n["association"] = "vertex";
    n["topology"] = "mesh";
    return n;
  };
  const char* comp[3] = {"u", "v", "w"};
  const bool want_vel = fields.count("velocity") || fields.count("mach") || fields.count("vorticity") ||
                        fields.count("qcriterion");
  const bool want_p = fields.count("pressure") || fields.count("mach");
  if (want_vel || want_p) {
    velocity_.assign(static_cast<std::size_t>(npts * 3), 0.0);  // 3 components also in 2D (w = 0)
    pressure_.assign(static_cast<std::size_t>(npts), 0.0);
    mach_.assign(static_cast<std::size_t>(npts), 0.0);
    const double g = s.gamma;
    for (long i = 0; i < npts; ++i) {
      const double* qi = q + i * nf;
      const double rho = qi[0];
      double ke = 0.0;
      for (int d = 0; d < dim; ++d) {
        const double u = rho != 0.0 ? qi[1 + d] / rho : 0.0;
        velocity_[i + d * npts] = u;
        ke += u * u;
      }
      const double p = (g - 1.0) * (qi[dim + 1] - 0.5 * rho * ke);
      pressure_[i] = p;
      mach_[i] = (rho > 0.0 && p > 0.0) ? std::sqrt(ke / (g * p / rho)) : 0.0;
    }
  }
  for (const auto& name : fields) {
    if (name == "density") {
      strided(field(name)["values"], 0);
    } else if (name == "energy") {
      strided(field(name)["values"], dim + 1);
    } else if (name == "momentum") {
      auto& n = field(name);
      for (int d = 0; d < dim; ++d) strided(n["values"][comp[d]], 1 + d);
    } else if (name == "velocity" || name == "vorticity" || name == "qcriterion") {
      if (out.has_path("fields/velocity")) continue;
      auto& n = field("velocity");
      for (int d = 0; d < 3; ++d) {  // Ascent's vorticity and qcriterion need 3 components
        n["values"][comp[d]].set_external(velocity_.data() + d * npts, static_cast<conduit::index_t>(npts));
      }
    } else if (name == "pressure") {
      field(name)["values"].set_external(pressure_);
    } else if (name == "mach") {
      field(name)["values"].set_external(mach_);
    } else if (name == "iblank") {
      auto& n = out["fields/iblank"];
      n["association"] = "element";
      n["topology"] = "mesh";
      n["values"].set_external(iblank_);
    } else if (name == "group" || name == "rank") {
      // the cell's wake3d group (which solver mesh) or MPI rank: Ascent
      // renumbers the domains of extracts, so this is the way to tell them apart
      auto& v = name == "group" ? group_ : rank_;
      v.assign(iblank_.size(), name == "group" ? m_.group : domain);
      auto& n = out["fields/" + name];
      n["association"] = "element";
      n["topology"] = "mesh";
      n["values"].set_external(v);
    } else if (name.rfind("field", 0) == 0) {
      strided(field(name)["values"], std::stoi(name.substr(5)));
    }
  }
  return ncell;
}

}  // namespace wake3d::insitu
