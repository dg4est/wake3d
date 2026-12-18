#include "wake3d/p4est_search.hpp"

#include <algorithm>

#include "wake3d/log.hpp"
#include "wake3d/solver_plugin.hpp"
#include "wake3d/sparse_exchange.hpp"
#include "wake3d/tioga_plugin.hpp"

namespace wake3d {
namespace {
constexpr int kTagDiscover = 7100;
constexpr int kTagPoints = 7110;  // and +1
constexpr int kTagCells = 7120;   // and +1
}  // namespace

P4estSearch* P4estSearch::active_ = nullptr;

P4estSearch::P4estSearch(const mpi::Comm& comm, const SolverPlugin& solver, int dim, bool off_body)
    : comm_(comm), solver_(solver), dim_(dim), off_body_(off_body) {}

P4estSearch::~P4estSearch() {
  if (active_ == this) active_ = nullptr;
}

bool P4estSearch::overlaps(int rank) const {
  return !built_ || overlap_[static_cast<std::size_t>(rank)] != 0;
}

void P4estSearch::build_maps(std::span<const double> points, std::span<const double> cell_boxes) {
  const int d = dim_;
  const std::size_t npts = points.size() / static_cast<std::size_t>(d);
  const bool has_box = !off_body_ && npts > 0;
  double t0 = MPI_Wtime();
  profile_ = {};

  const auto flags = comm_.allgather<int>(has_box ? 1 : 0);
  std::vector<int> owners;
  for (int r = 0; r < comm_.size(); ++r)
    if (flags[static_cast<std::size_t>(r)]) owners.push_back(r);

  recv_.clear();
  send_.clear();
  overlap_.assign(static_cast<std::size_t>(comm_.size()), 0);
  // No near-body boxes anywhere (e.g. every solver exports the octree
  // functions): the maps are unknown, so every rank may overlap and the IGBP
  // gather falls back to the full gather, as in the original driver.
  built_ = !owners.empty();
  if (!built_) return;

  // this rank's box: [lo(dim), hi(dim)]
  std::vector<double> box;
  if (has_box) {
    box.assign(points.begin(), points.begin() + d);
    box.insert(box.end(), points.begin(), points.begin() + d);
    for (std::size_t i = 0; i < npts; ++i) {
      for (int j = 0; j < d; ++j) {
        const double x = points[i * static_cast<std::size_t>(d) + static_cast<std::size_t>(j)];
        box[static_cast<std::size_t>(j)] = std::min(box[static_cast<std::size_t>(j)], x);
        box[static_cast<std::size_t>(d + j)] = std::max(box[static_cast<std::size_t>(d + j)], x);
      }
    }
  }
  const auto boxes = comm_.allgatherv<double>(box);

  const int nbox = static_cast<int>(owners.size());
  std::vector<double> lo(static_cast<std::size_t>(nbox * d)), hi(static_cast<std::size_t>(nbox * d));
  for (int b = 0; b < nbox; ++b) {
    for (int j = 0; j < d; ++j) {
      lo[static_cast<std::size_t>(b * d + j)] = boxes[static_cast<std::size_t>(2 * d * b + j)];
      hi[static_cast<std::size_t>(b * d + j)] = boxes[static_cast<std::size_t>(2 * d * b + d + j)];
    }
  }
  std::vector<int> hit(static_cast<std::size_t>(nbox), 0);
  profile_[0] = MPI_Wtime() - t0;
  t0 = MPI_Wtime();
  profile_[3] = nbox;
  const std::size_t ncell = cell_boxes.size() / static_cast<std::size_t>(2 * d);
  if (off_body_ && ncell > 0) {
    // The solver tests every box against every local tree: its time grows with
    // the number of near-body ranks. Only a box that reaches the box of one of
    // this rank's cells can hit: a coarse grid over the rank marks where its cells
    // are (a little wider: the solver's test may have a tolerance).
    constexpr int G = 32;
    double mlo[3] = {0, 0, 0}, mhi[3] = {0, 0, 0}, h[3] = {1, 1, 1};
    for (int j = 0; j < d; ++j) {
      mlo[j] = cell_boxes[static_cast<std::size_t>(j)];
      mhi[j] = cell_boxes[static_cast<std::size_t>(d + j)];
    }
    for (std::size_t c = 0; c < ncell; ++c)
      for (int j = 0; j < d; ++j) {
        mlo[j] = std::min(mlo[j], cell_boxes[2 * d * c + static_cast<std::size_t>(j)]);
        mhi[j] = std::max(mhi[j], cell_boxes[2 * d * c + static_cast<std::size_t>(d + j)]);
      }
    double widest = 0;
    for (int j = 0; j < d; ++j) widest = std::max(widest, mhi[j] - mlo[j]);
    const double pad = 1.0e-6 * widest;
    for (int j = 0; j < d; ++j) {
      mlo[j] -= pad;
      mhi[j] += pad;
      h[j] = std::max((mhi[j] - mlo[j]) / G, 1.0e-300);
    }
    // grid cells from lo to hi, clipped; false if the range misses the grid
    const auto range = [&](const double* lo_, const double* hi_, int* a, int* b) {
      for (int j = 0; j < 3; ++j) a[j] = b[j] = 0;
      for (int j = 0; j < d; ++j) {
        if (lo_[j] - pad > mhi[j] || hi_[j] + pad < mlo[j]) return false;
        a[j] = std::clamp(static_cast<int>((lo_[j] - pad - mlo[j]) / h[j]), 0, G - 1);
        b[j] = std::clamp(static_cast<int>((hi_[j] + pad - mlo[j]) / h[j]), 0, G - 1);
      }
      return true;
    };
    std::vector<char> filled(static_cast<std::size_t>(G) * G * (d == 3 ? G : 1), 0);
    int a[3], b[3];
    for (std::size_t c = 0; c < ncell; ++c) {
      if (!range(&cell_boxes[2 * d * c], &cell_boxes[2 * d * c + static_cast<std::size_t>(d)], a, b)) continue;
      for (int k = a[2]; k <= b[2]; ++k)
        for (int j = a[1]; j <= b[1]; ++j)
          for (int i = a[0]; i <= b[0]; ++i) filled[(static_cast<std::size_t>(k) * G + j) * G + i] = 1;
    }
    std::vector<int> near;
    std::vector<double> near_lo, near_hi;
    for (int bx = 0; bx < nbox; ++bx) {
      if (!range(&lo[static_cast<std::size_t>(bx * d)], &hi[static_cast<std::size_t>(bx * d)], a, b)) continue;
      bool reach = false;
      for (int k = a[2]; k <= b[2] && !reach; ++k)
        for (int j = a[1]; j <= b[1] && !reach; ++j)
          for (int i = a[0]; i <= b[0] && !reach; ++i)
            reach = filled[(static_cast<std::size_t>(k) * G + j) * G + i] != 0;
      if (!reach) continue;
      near.push_back(bx);
      near_lo.insert(near_lo.end(), lo.begin() + bx * d, lo.begin() + (bx + 1) * d);
      near_hi.insert(near_hi.end(), hi.begin() + bx * d, hi.begin() + (bx + 1) * d);
    }
    profile_[3] = static_cast<double>(near.size());
    std::vector<int> near_hit(near.size(), 0);
    if (!near.empty())
      solver_.bounding_box_intersection(static_cast<int>(near.size()), near_lo.data(), near_hi.data(),
                                        near_hit.data());
    for (std::size_t i = 0; i < near.size(); ++i) hit[static_cast<std::size_t>(near[i])] = near_hit[i];
  } else {
    solver_.bounding_box_intersection(nbox, lo.data(), hi.data(), hit.data());
  }

  profile_[1] = MPI_Wtime() - t0;
  t0 = MPI_Wtime();
  for (int b = 0; b < nbox; ++b)
    if (hit[static_cast<std::size_t>(b)]) recv_.push_back(owners[static_cast<std::size_t>(b)]);
  send_ = mpi::discover_sources(comm_, recv_, kTagDiscover);
  profile_[2] = MPI_Wtime() - t0;

  for (int r : recv_) overlap_[static_cast<std::size_t>(r)] = 1;
  for (int r : send_) overlap_[static_cast<std::size_t>(r)] = 1;
}

void P4estSearch::install(const TiogaPlugin& tioga) {
  active_ = this;
  tioga.set_p4est_search_callback(&search_callback, &intersect_callback);
}

void P4estSearch::search_callback(double* x, int* process_id, int* cell_id, int* npts) {
  active_->search(x, process_id, cell_id, *npts);
}

void P4estSearch::intersect_callback(int* proc, int* overlap) {
  *overlap = (active_ && active_->built_) ? active_->overlap_[static_cast<std::size_t>(*proc)] : 1;
}

void P4estSearch::search(double* x, int* process_id, int* cell_id, int npts) {
  std::fill(cell_id, cell_id + npts, -1);
  std::fill(process_id, process_id + npts, -1);
  const std::size_t d = static_cast<std::size_t>(dim_);
  const std::span<const double> pts(x, d * static_cast<std::size_t>(npts));

  build_maps(pts);

  // near-body -> off-body: the points
  std::vector<std::span<const double>> point_sends(send_.size(), pts);
  const auto recv_pts = mpi::neighbor_exchange<double>(comm_, send_, point_sends, recv_, kTagPoints);

  // off-body: which of my cells holds each point
  std::vector<std::vector<int>> found(recv_pts.size());
  for (std::size_t j = 0; j < recv_pts.size(); ++j) {
    const int n = static_cast<int>(recv_pts[j].size() / d);
    found[j].resize(static_cast<std::size_t>(n));
    solver_.point_inclusion(n, const_cast<double*>(recv_pts[j].data()), found[j].data());
  }

  // off-body -> near-body: the cell ids, one set per overlapping off-body rank
  std::vector<std::span<const int>> cell_sends(found.begin(), found.end());
  const auto recv_cells = mpi::neighbor_exchange<int>(comm_, recv_, cell_sends, send_, kTagCells);

  // the first off-body rank (in rank order) that found the point owns it
  if (off_body_) return;
  int missing = 0;
  for (int p = 0; p < npts; ++p) {
    for (std::size_t i = 0; i < send_.size(); ++i) {
      const int c = recv_cells[i][static_cast<std::size_t>(p)];
      if (c > -1) {
        cell_id[p] = c;
        process_id[p] = send_[i];
        break;
      }
    }
    if (cell_id[p] == -1) ++missing;
  }
  if (missing > 0) log::rank_warn("%d of %d points not found in the p4est search", missing, npts);
}

}  // namespace wake3d
