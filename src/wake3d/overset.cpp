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
      search_(std::make_unique<P4estSearch>(comm, solver, settings.dim, solver.has_bounding_box_intersection())),
      turbulence_(comm, tioga, solver, s_.nfield, s_.group, s_.high_order_group,
                  s_.accept_turbulence, s_.turbulence_value) {}

void OversetCoupler::set_mesh(const MeshView& mesh) {
  mesh_ = mesh;
  turbulence_.set_mesh(mesh_);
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

std::vector<double> OversetCoupler::cell_boxes() const {
  // off-body ranks only: lo(dim), hi(dim) of every cell
  std::vector<double> boxes;
  if (!s_.off_body_group) return boxes;
  const std::size_t d = static_cast<std::size_t>(s_.dim);
  static constexpr CellType types[6] = {CellType::Tri, CellType::Quad, CellType::Tet,
                                        CellType::Pyramid, CellType::Prism, CellType::Hex};
  for (CellType type : types) {
    const CellBlock& blk = mesh_.block(type);
    const int nv = nodes_per_cell(type);
    for (int c = 0; c < blk.count; ++c) {
      const int* v = blk.conn + nv * c;
      const std::size_t at = boxes.size();
      boxes.insert(boxes.end(), 2 * d, 0.0);
      for (int k = 0; k < nv; ++k) {
        const double* x = &xyz_[d * static_cast<std::size_t>(v[k] - 1)];
        for (std::size_t j = 0; j < d; ++j) {
          boxes[at + j] = k ? std::min(boxes[at + j], x[j]) : x[j];
          boxes[at + d + j] = k ? std::max(boxes[at + d + j], x[j]) : x[j];
        }
      }
    }
  }
  return boxes;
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

void OversetCoupler::register_sliding() {
  if (s_.sliding.empty()) return;
  for (std::size_t i = 0; i < s_.sliding.size(); ++i) {
    const SlidingInterfaceSpec& in = s_.sliding[i];
    for (int side = 0; side < 2; ++side) {
      const SlidingSideSpec& spec = in.side[static_cast<std::size_t>(side)];
      if (spec.group != s_.group || spec.body != mesh_.body_tag) continue;
      // every rank of the body registers its side, with or without nodes
      int nnodes = 0;
      int* nodes = nullptr;
      for (const SlidingSet& set : mesh_.sliding) {
        if (set.id == spec.id) {
          nnodes = set.nnodes;
          nodes = set.nodes;
          break;
        }
      }
      tioga_.register_sliding_interface(static_cast<int>(i) + 1, side + 1, in.master, static_cast<int>(in.mode),
                                        in.layers, nnodes, nodes);
    }
  }
  if (!sliding_checked_) {
    check_sliding();
    sliding_checked_ = true;
  }
}

void OversetCoupler::check_sliding() const {
  // each side of each interface must have nodes on some rank
  const std::size_t n = 2 * s_.sliding.size();
  std::vector<long long> count(n, 0);
  for (std::size_t i = 0; i < s_.sliding.size(); ++i) {
    for (std::size_t side = 0; side < 2; ++side) {
      const SlidingSideSpec& spec = s_.sliding[i].side[side];
      if (spec.group != s_.group || spec.body != mesh_.body_tag) continue;
      for (const SlidingSet& set : mesh_.sliding) {
        if (set.id == spec.id) count[2 * i + side] += set.nnodes;
      }
    }
  }
  MPI_Allreduce(MPI_IN_PLACE, count.data(), static_cast<int>(n), MPI_LONG_LONG, MPI_SUM, comm_.get());
  for (std::size_t k = 0; k < n; ++k) {
    if (count[k] > 0) continue;
    const SlidingSideSpec& spec = s_.sliding[k / 2].side[k % 2];
    throw Error(log::format("sliding%zu side %zu: no solver reports nodes for boundary %d of body %d in group %d "
                            "(driver_interface_get_sliding_count/_nodes)",
                            k / 2, k % 2 + 1, spec.id, spec.body, spec.group),
                true);
  }
  log::info(" [wake3d] sliding interfaces: %zu, nodes per side: %s", s_.sliding.size(), [&] {
    std::string list;
    for (std::size_t k = 0; k < n; k += 2) list += log::format("%s%lld|%lld", k ? ", " : "", count[k], count[k + 1]);
    return list;
  }().c_str());
}

void OversetCoupler::report_sliding() const {
  int nband = 0, nunserved = 0;
  if (s_.sliding.empty() || !tioga_.sliding_band_count(nband, nunserved)) return;
  if (nunserved > 0) {
    log::warn("sliding interfaces: %d of %d band nodes found no donor in the other body (left as field nodes)",
              nunserved, nband);
  }
}

void OversetCoupler::register_and_connect(bool user_resolution) {
  if (!user_resolution && s_.atm_mode) compress_atmospheric_grid();
  register_grid(user_resolution);
  register_sliding();

  if (s_.high_order_group) {
    tioga_.set_cell_iblank(mesh_.iblank_cell);
    const HighOrderCallbacks& ho = mesh_.high_order;
    tioga_.set_high_order_callbacks(ho.count_receptor_nodes, ho.create_receptor_nodes,
                                    ho.donor_inclusion_test, reinterpret_cast<void*>(ho.create_donor_frac),
                                    ho.convert_to_receptor_coefficients);
    if (s_.face_exchange) {
      SolverPlugin::CountFacesFn* count = nullptr;
      SolverPlugin::GetFacesFn* get = nullptr;
      SolverPlugin::SetFaceValuesFn* set = nullptr;
      SolverPlugin::CellsWithDataFn* data = nullptr;
      if (!solver_.face_callbacks(count, get, set, data)) {
        throw Error(log::format("overset_exchange: face: solver %s cannot receive at faces "
                                "(driver_interface_get_face_callbacks; see its log for settings that rule it out)",
                                solver_.name().c_str()),
                    true);
      }
      tioga_.set_face_callbacks(count, get, set, data);
      SolverPlugin::DonorGradientsFn* donor = nullptr;
      solver_.face_gradient_callbacks(donor, set);
      tioga_.set_face_gradient_callbacks(donor, set);
      solver_.candidate_face_callbacks(count, get);
      tioga_.set_candidate_face_callbacks(count, get);
    } else if (SolverPlugin::CellsWithDataFn* data = solver_.cells_with_data()) {
      tioga_.set_cells_with_data_callback(data);
    }
  }

  if (!user_resolution) {
    if (s_.off_body_group) tioga_.set_p4est();
    search_->build_maps(xyz_, cell_boxes());
    search_->install(tioga_);
  }

  set_resolutions(user_resolution);
  tioga_.preprocess_grids();
  tioga_.perform_connectivity();
  solver_.iblank_corrector();
  if (s_.high_order_mode) tioga_.perform_connectivity_high_order();
  report_sliding();  // after the receptor-point decision, which may drop band receptors
}

void OversetCoupler::data_update() {
  tioga_.data_update(mesh_.soln, s_.nfield);
  turbulence_.update(mesh_);
}

/** overset_coupling<g>: lagged: the flag of the samples (row 2n, value 4; 1 for an implicit
 *  solver) becomes kHoldFlag at every node, so that receivers keep this group's values at the
 *  start of the step as well (node-based solvers; buffer [node][3n][nvar]). The flag is
 *  interpolated like the data, and a donor cell may hold nodes whose values came from another
 *  mesh in the same exchange (receptor nodes, near the ground): a receiver holds a point above
 *  1.5, so with 64 a point with a share of 1/40 or more of this group's nodes is held, while
 *  points from implicit groups alone stay at 1 at most. */
constexpr double kHoldFlag = 64.0;
static double* mark_hold(double* q, int nnode, int nvar, int n, bool hold) {
  if (!hold || !q || nvar < 4) return q;
  for (long i = 0; i < nnode; ++i) q[(i * 3 * n + 2 * n) * nvar + 3] = kHoldFlag;
  return q;
}

void OversetCoupler::data_update_window_start() {
  const int n = s_.time_samples;
  window_starts_ = std::min(window_starts_ + 1, n);
  const bool hold = s_.receive_lagged && !mesh_.is_high_order();
  // (sets of n time levels: q, c, d; a donor's receptor nodes, which hold the receiver's
  //  data of this update near a buried base, give their newest level to all levels, so
  //  that the receiver does not extrapolate its own data back to itself)
  tioga_.data_update_samples(mark_hold(solver_.send_samples(false, s_.nfield, n), mesh_.nnode, s_.nfield, n, hold),
                             s_.nfield, 3 * n, n);
  // one valid sample: the receptors keep the values at the start of the window
  solver_.receive_samples(false, s_.nfield, n, s_.receive_lagged ? 1 : window_starts_);
  turbulence_.update(mesh_);
}

void OversetCoupler::data_update_window_end() {
  const bool hold = s_.receive_lagged && !mesh_.is_high_order();
  tioga_.data_update_samples(mark_hold(solver_.send_samples(true, s_.nfield, 1), mesh_.nnode, s_.nfield, 1, hold),
                             s_.nfield, 3);  // collective
  if (!s_.receive_lagged) solver_.receive_samples(true, s_.nfield, 1, 1);
}

}  // namespace wake3d
