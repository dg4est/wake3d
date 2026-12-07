#include "wake3d/overset.hpp"

#include <algorithm>
#include <limits>

#include "wake3d/log.hpp"
#include "wake3d/solver_plugin.hpp"
#include "wake3d/tioga_plugin.hpp"

namespace wake3d {

OversetCoupler::OversetCoupler(const mpi::Comm& comm, const TiogaPlugin& tioga, const SolverPlugin& solver,
                               OversetSettings settings)
    : comm_(comm),
      tioga_(tioga),
      solver_(solver),
      s_(settings),
      search_(std::make_unique<P4estSearch>(comm, solver, settings.dim, solver.has_bounding_box_intersection())) {}

void OversetCoupler::set_mesh(const MeshView& mesh) {
  mesh_ = mesh;
  translate();
}

void OversetCoupler::translate() {
  const std::size_t d = static_cast<std::size_t>(s_.dim);
  xyz_.resize(d * static_cast<std::size_t>(mesh_.nnode));
  update_coordinates();
}

void OversetCoupler::update_coordinates() {
  const std::size_t d = static_cast<std::size_t>(s_.dim);
  const std::size_t n = static_cast<std::size_t>(mesh_.nnode);
  if (xyz_.size() != d * n) {
    throw Error("update_coordinates: the solver's node count changed without a regrid");
  }
  for (std::size_t i = 0; i < n; ++i)
    for (std::size_t j = 0; j < d; ++j) xyz_[d * i + j] = mesh_.xgeom[d * i + j] + s_.translation[j];
}

void OversetCoupler::amr_bounding_box(std::array<double, 3>& lo, std::array<double, 3>& hi,
                                      double& dx) const {
  std::array<double, 3> llo{1e15, 1e15, 1e15}, lhi{-1e15, -1e15, -1e15};
  double ldx = 0.0;
  if (s_.off_body_group) {
    const CellBlock& hex = mesh_.block(CellType::Hex);
    for (int c = 0; c < hex.count; ++c) {
      const int* v = hex.conn + 8 * c;
      for (int k = 0; k < 8; ++k) {
        const double* x = &xyz_[3 * static_cast<std::size_t>(v[k] - 1)];
        for (int j = 0; j < 3; ++j) {
          llo[static_cast<std::size_t>(j)] = std::min(llo[static_cast<std::size_t>(j)], x[j]);
          lhi[static_cast<std::size_t>(j)] = std::max(lhi[static_cast<std::size_t>(j)], x[j]);
        }
      }
      // hexes of the octree are axis-aligned: x extent of the cell
      ldx = std::max(ldx, mesh_.xgeom[3 * (v[1] - 1)] - mesh_.xgeom[3 * (v[0] - 1)]);
    }
  }
  MPI_Allreduce(llo.data(), lo.data(), 3, MPI_DOUBLE, MPI_MIN, comm_.get());
  MPI_Allreduce(lhi.data(), hi.data(), 3, MPI_DOUBLE, MPI_MAX, comm_.get());
  MPI_Allreduce(&ldx, &dx, 1, MPI_DOUBLE, MPI_MAX, comm_.get());
}

/** The atmospheric grid keeps only the hexes near the faces of the off-body
 *  (AMR) box (all but the low-y face). The solver's hex list is compacted in
 *  place, once; later registrations reuse the compacted count. */
void OversetCoupler::compress_atmospheric_grid() {
  CellBlock& hex = mesh_.block(CellType::Hex);
  if (atm_compressed_) {
    if (s_.atm_group) hex.count = atm_nhex_;
    return;
  }
  std::array<double, 3> lo{}, hi{};
  double dx = 0.0;
  amr_bounding_box(lo, hi, dx);
  log::info(" [wake3d] AMR dx %f", dx);
  const double overlap = 1.1 * dx;

  if (s_.atm_group) {
    if (mesh_.block(CellType::Tet).count || mesh_.block(CellType::Prism).count ||
        mesh_.block(CellType::Pyramid).count) {
      log::rank_warn("the atmospheric grid is assumed to be all hexahedra");
    }
    auto near = [overlap](double x, double plane) { return x > plane - overlap && x < plane + overlap; };
    int kept = 0;
    for (int c = 0; c < hex.count; ++c) {
      int* v = hex.conn + 8 * c;
      bool keep = false;
      for (int k = 0; k < 8 && !keep; ++k) {
        const double* x = &xyz_[3 * static_cast<std::size_t>(v[k] - 1)];
        keep = near(x[0], lo[0]) || near(x[0], hi[0]) || near(x[1], hi[1]) || near(x[2], lo[2]) ||
               near(x[2], hi[2]);
      }
      if (keep) {
        std::copy(v, v + 8, hex.conn + 8 * kept);
        ++kept;
      }
    }
    if (kept < hex.count) log::rank_warn("atmospheric hexahedra before %d and after %d", hex.count, kept);
    atm_nhex_ = kept;
    hex.count = kept;
  }
  atm_compressed_ = true;
}

void OversetCoupler::set_resolutions(bool user_resolution) {
  node_res_.clear();
  cell_res_.clear();
  const bool forced = (!s_.atm_group && user_resolution) || (s_.atm_group && !user_resolution) ||
                      s_.receptor_only;
  if (forced) {
    // 1e15 must match TIOGA's internal BIGVALUE
    const double big = (user_resolution || s_.receptor_only) ? 1.0e15 : 1.0e9;
    node_res_.assign(static_cast<std::size_t>(mesh_.nnode), big);
    cell_res_.assign(static_cast<std::size_t>(mesh_.total_cells()), big);
  }
  tioga_.set_resolutions(node_res_.empty() ? nullptr : node_res_.data(),
                         cell_res_.empty() ? nullptr : cell_res_.data());
}

void OversetCoupler::register_grid(bool user_resolution) {
  // the initialization pass of an atmospheric run registers no walls
  const int nwbc = user_resolution ? 0 : mesh_.nwbc;
  if (s_.dim == 2) {
    const CellBlock& tri = mesh_.block(CellType::Tri);
    const CellBlock& quad = mesh_.block(CellType::Quad);
    const int nv[2] = {3, 4};
    const int count[2] = {tri.count, quad.count};
    int* conn[2] = {tri.conn, quad.conn};
    tioga_.register_grid(s_.global_body_tag, mesh_.nnode, xyz_.data(), mesh_.iblank, nwbc, mesh_.nobc,
                         mesh_.iwbcnode, mesh_.iobcnode, 2, nv, count, conn);
  } else {
    static constexpr CellType types[4] = {CellType::Tet, CellType::Pyramid, CellType::Prism, CellType::Hex};
    int nv[4], count[4];
    int* conn[4];
    for (int i = 0; i < 4; ++i) {
      nv[i] = nodes_per_cell(types[i]);
      count[i] = mesh_.block(types[i]).count;
      conn[i] = mesh_.block(types[i]).conn;
    }
    tioga_.register_grid(s_.global_body_tag, mesh_.nnode, xyz_.data(), mesh_.iblank, nwbc, mesh_.nobc,
                         mesh_.iwbcnode, mesh_.iobcnode, 4, nv, count, conn);
  }
}

void OversetCoupler::register_and_connect(bool user_resolution) {
  if (!user_resolution && s_.atm_mode) compress_atmospheric_grid();
  register_grid(user_resolution);

  if (s_.high_order_group) {
    tioga_.set_cell_iblank(mesh_.iblank_cell);
    const HighOrderCallbacks& ho = mesh_.high_order;
    tioga_.set_high_order_callbacks(ho.count_receptor_nodes, ho.create_receptor_nodes,
                                    ho.donor_inclusion_test, reinterpret_cast<void*>(ho.create_donor_frac),
                                    ho.convert_to_receptor_coefficients);
  }

  if (!user_resolution) {
    if (s_.off_body_group) tioga_.set_p4est();
    search_->build_maps(xyz_);
    search_->install(tioga_);
  }

  set_resolutions(user_resolution);
  tioga_.preprocess_grids();
  tioga_.perform_connectivity();
  solver_.iblank_flipper();
  if (s_.high_order_mode) tioga_.perform_connectivity_high_order();
}

void OversetCoupler::data_update() const { tioga_.data_update(mesh_.soln, s_.nfield); }

}  // namespace wake3d
