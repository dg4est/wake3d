/**
 * \file   p4est_search.hpp
 * \brief  Point search in the off-body octree (p4est) for TIOGA, and the
 *         near-body/off-body overlap maps it is built on.
 *
 * Every near-body rank with points sends its bounding box to all ranks; each
 * off-body rank keeps the near-body ranks whose box meets its part of the
 * octree (its "receive" ranks), and each near-body rank learns which off-body
 * ranks those are (its "send" ranks) by a sparse handshake. Points and cell
 * ids then travel only between overlapping ranks.
 */
#pragma once

#include <array>
#include <span>
#include <vector>

#include "wake3d/mpi.hpp"

namespace wake3d {

class SolverPlugin;
class TiogaPlugin;

class P4estSearch {
 public:
  /** \p off_body: this rank holds part of the octree (its solver has
   *  driver_interface_bounding_box_intersection). */
  P4estSearch(const mpi::Comm& comm, const SolverPlugin& solver, int dim, bool off_body);
  ~P4estSearch();
  P4estSearch(const P4estSearch&) = delete;
  P4estSearch& operator=(const P4estSearch&) = delete;

  /** Rebuilds the overlap maps from this rank's points (dim per point; only
   *  near-body ranks' points count). \p cell_boxes: the boxes of this rank's
   *  cells (lo(dim), hi(dim) per cell); an off-body rank then asks its solver only
   *  about the near-body boxes that reach one of them. Collective. */
  void build_maps(std::span<const double> points, std::span<const double> cell_boxes = {});
  bool built() const { return built_; }
  /** Of the last build_maps: seconds for the boxes, the solver's intersection test and the
   *  source discovery, then the boxes the solver tested. */
  const std::array<double, 4>& profile() const { return profile_; }
  /** Near-body ranks whose points overlap this rank's octree part. */
  const std::vector<int>& recv_ranks() const { return recv_; }
  /** Off-body ranks this rank's points overlap. */
  const std::vector<int>& send_ranks() const { return send_; }
  bool overlaps(int rank) const;

  /** Makes this the instance behind TIOGA's search callbacks and registers them. */
  void install(const TiogaPlugin& tioga);

 private:
  static void search_callback(double* x, int* process_id, int* cell_id, int* npts);
  static void intersect_callback(int* proc, int* overlap);
  void search(double* x, int* process_id, int* cell_id, int npts);

  const mpi::Comm& comm_;
  const SolverPlugin& solver_;
  int dim_;
  bool off_body_;
  bool built_ = false;
  std::array<double, 4> profile_{};
  std::vector<int> recv_;
  std::vector<int> send_;
  std::vector<unsigned char> overlap_;  ///< per rank: recv or send neighbor

  static P4estSearch* active_;
};

}  // namespace wake3d
