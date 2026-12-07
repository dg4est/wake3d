#include "wake3d/surface_regrid.hpp"

#include <algorithm>
#include <cmath>

#include "wake3d/log.hpp"
#include "wake3d/solver_plugin.hpp"
#include "wake3d/tioga_plugin.hpp"

namespace wake3d {
namespace {

constexpr int kSurfaceMesh = 1;  // coupling mesh: near-body outer boundary faces
constexpr int kPointMesh = 2;    // coupling mesh: off-body cell centers
constexpr int kSurfaceMap = 1;   // mapping: surface -> centers
constexpr double kFar = 1.0e300;  // no surface anywhere

constexpr CellType k2D[] = {CellType::Tri, CellType::Quad};
constexpr CellType k3D[] = {CellType::Tet, CellType::Pyramid, CellType::Prism, CellType::Hex};

// TIOGA is never handed a null array, even for an empty mesh
template <class T>
T* nonnull(std::vector<T>& v) {
  static T dummy[4] = {};
  return v.empty() ? dummy : v.data();
}

}  // namespace

int BoundarySurface::face_count(int t, int dim) const {
  const int nv = (dim == 2) ? 2 : 3 + t;
  return static_cast<int>(faces[static_cast<std::size_t>(t)].size()) / nv;
}

BoundarySurface extract_boundary_surface(const MeshView& mesh, std::span<const double> xyz,
                                         std::span<const unsigned char> on_boundary) {
  const int dim = mesh.dim;
  const std::size_t d = static_cast<std::size_t>(dim);
  BoundarySurface s;

  // faces (0-based mesh nodes): 2D segments in slot 0; 3D triangles 0, quadrilaterals 1
  std::array<std::vector<int>, 2> faces;
  auto collect = [&](CellType type) {
    const CellBlock& b = mesh.block(type);
    if (!b.conn) return;
    const int npc = nodes_per_cell(type);
    const CellFaces& cf = cell_faces(type);
    for (int c = 0; c < b.count; ++c) {
      const int* v = b.conn + static_cast<std::ptrdiff_t>(npc) * c;
      for (int f = 0; f < cf.nfaces; ++f) {
        const int nv = cf.face_vertices(f);
        bool all = true;
        for (int k = 0; k < nv && all; ++k) all = on_boundary[static_cast<std::size_t>(v[cf.face[f][k]] - 1)] != 0;
        if (!all) continue;
        auto& out = faces[nv == 4 ? 1 : 0];
        for (int k = 0; k < nv; ++k) out.push_back(v[cf.face[f][k]] - 1);
      }
    }
  };
  if (dim == 2) {
    for (CellType t : k2D) collect(t);
  } else {
    for (CellType t : k3D) collect(t);
  }

  // node spacing: mean length of the face edges at the node
  const std::size_t nn = static_cast<std::size_t>(mesh.nnode);
  std::vector<int> local(nn, -1);
  std::vector<double> hsum(nn, 0.0);
  std::vector<int> hcount(nn, 0);
  for (int t = 0; t < 2; ++t) {
    const int nv = (dim == 2) ? 2 : 3 + t;
    const auto& fv = faces[static_cast<std::size_t>(t)];
    for (std::size_t i = 0; i < fv.size(); i += static_cast<std::size_t>(nv)) {
      const int nedge = (nv == 2) ? 1 : nv;  // a segment has one edge
      for (int k = 0; k < nedge; ++k) {
        const std::size_t a = static_cast<std::size_t>(fv[i + static_cast<std::size_t>(k)]);
        const std::size_t b = static_cast<std::size_t>(fv[i + static_cast<std::size_t>((k + 1) % nv)]);
        double len2 = 0.0;
        for (std::size_t j = 0; j < d; ++j) {
          const double dx = xyz[d * a + j] - xyz[d * b + j];
          len2 += dx * dx;
        }
        const double len = std::sqrt(len2);
        hsum[a] += len;
        hsum[b] += len;
        ++hcount[a];
        ++hcount[b];
      }
      for (int k = 0; k < nv; ++k) {
        int& l = local[static_cast<std::size_t>(fv[i + static_cast<std::size_t>(k)])];
        if (l < 0) l = s.nnode++;
      }
    }
  }

  s.xyz.resize(d * static_cast<std::size_t>(s.nnode));
  s.h.resize(static_cast<std::size_t>(s.nnode));
  for (std::size_t i = 0; i < nn; ++i) {
    if (local[i] < 0) continue;
    const std::size_t n = static_cast<std::size_t>(local[i]);
    for (std::size_t k = 0; k < d; ++k) s.xyz[d * n + k] = xyz[d * i + k];
    s.h[n] = hcount[i] ? hsum[i] / hcount[i] : 0.0;
  }
  for (int t = 0; t < 2; ++t) {
    auto& fv = faces[static_cast<std::size_t>(t)];
    for (int& v : fv) v = local[static_cast<std::size_t>(v)] + 1;
    s.faces[static_cast<std::size_t>(t)] = std::move(fv);
  }
  return s;
}

SurfaceRegrid* SurfaceRegrid::active_ = nullptr;

SurfaceRegrid::SurfaceRegrid(const mpi::Comm& comm, const TiogaPlugin& tioga, const SolverPlugin& solver,
                             int dim, bool off_body)
    : comm_(comm), tioga_(tioga), solver_(solver), dim_(dim), off_body_(off_body) {}

SurfaceRegrid::~SurfaceRegrid() {
  if (active_ == this) active_ = nullptr;
}

void SurfaceRegrid::check() const {
  bool ok = tioga_.has_coupling_meshes();
  if (off_body_ && !solver_.has_surface_regrid()) ok = false;
  if (!comm_.all(ok)) {
    throw Error("regrid_surface: 1 needs tioga_register_coupling_mesh_ (TIOGA) and "
                "driver_interface_surface_regrid (off-body solver)",
                true);
  }
}

bool SurfaceRegrid::query_round(bool active) const { return comm_.any(active); }

void SurfaceRegrid::query_points(int n, double* x, double* dist, double* h) {
  const std::size_t d = static_cast<std::size_t>(dim_);
  const std::size_t nvar = d + 1;
  tioga_.register_point_mesh(kPointMesh, n, x);
  tioga_.compute_mappings();
  std::vector<double> q(nvar * static_cast<std::size_t>(std::max(n, 1)), kFar);
  tioga_.map_data(kSurfaceMap, nonnull(values_), q.data(), static_cast<int>(nvar));
  for (std::size_t i = 0; i < static_cast<std::size_t>(n); ++i) {
    double s = 0.0;
    for (std::size_t k = 0; k < d; ++k) {
      const double dx = q[nvar * i + k] - x[d * i + k];
      s += dx * dx;
    }
    dist[i] = std::sqrt(s);
    h[i] = (q[nvar * i + d] < 0.1 * kFar) ? q[nvar * i + d] : 0.0;
  }
}

void SurfaceRegrid::query_callback(int* n, double* x, double* dist, double* h) {
  active_->query_round(true);
  active_->query_points(*n, x, dist, h);
}

void SurfaceRegrid::prepare(const MeshView& mesh, std::span<const double> xyz) {
  // this rank's surface (the off-body grid has none)
  if (off_body_ || mesh.nobc <= 0) {
    surface_ = BoundarySurface{};
  } else {
    std::vector<unsigned char> on(static_cast<std::size_t>(mesh.nnode), 0);
    for (int i = 0; i < mesh.nobc; ++i) on[static_cast<std::size_t>(mesh.iobcnode[i] - 1)] = 1;
    surface_ = extract_boundary_surface(mesh, xyz, on);
  }
  const std::size_t d = static_cast<std::size_t>(dim_);
  values_.resize((d + 1) * static_cast<std::size_t>(surface_.nnode));
  for (std::size_t n = 0; n < static_cast<std::size_t>(surface_.nnode); ++n) {
    for (std::size_t k = 0; k < d; ++k) values_[(d + 1) * n + k] = surface_.xyz[d * n + k];
    values_[(d + 1) * n + d] = surface_.h[n];
  }

  tioga_.register_surface_mesh(kSurfaceMesh, dim_, surface_.nnode, nonnull(surface_.xyz),
                               surface_.face_count(0, dim_), nonnull(surface_.faces[0]),
                               surface_.face_count(1, dim_), nonnull(surface_.faces[1]));
  if (!mapping_defined_) {
    tioga_.define_mapping(kSurfaceMap, kSurfaceMesh, kPointMesh, 1, 0);
    mapping_defined_ = true;
  }
}

int SurfaceRegrid::run() {
  // the off-body ranks query, the others answer
  active_ = this;
  int nquery = 0;
  if (off_body_) {
    solver_.surface_regrid(&query_callback);
    query_round(false);
  } else {
    while (query_round(false)) {
      query_points(0, nullptr, nullptr, nullptr);
      ++nquery;
    }
  }
  return comm_.max(nquery);
}

}  // namespace wake3d
