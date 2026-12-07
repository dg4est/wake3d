/**
 * \file   igbp.hpp
 * \brief  Inter-grid boundary points (IGBP): the near-body points the off-body
 *         solver refines around.
 */
#pragma once

#include <span>
#include <vector>

#include "wake3d/mpi.hpp"

namespace wake3d {

class SolverPlugin;
class P4estSearch;

class IgbpGather {
 public:
  IgbpGather(const mpi::Comm& comm, const SolverPlugin& solver, int dim);

  /** Asks the solver for its IGBP list (index and spacing, solver memory). */
  void fetch_local();

  /** Every rank gets every IGBP: needed the first time, when dg4est builds its
   *  tree. Collective. */
  void gather_all(std::span<const double> xyz);
  /** Off-body ranks get the IGBP of the near-body ranks that overlap them;
   *  near-body ranks keep their own. Uses the maps of \p search, falling back
   *  to gather_all when they were never built. Collective. */
  void gather_overlapping(std::span<const double> xyz, const P4estSearch& search);

  /** Passes the gathered points to the solver's driver_interface_igbp_regrid. */
  void regrid() ;

  int count() const { return static_cast<int>(dx_.size()); }

 private:
  /** This rank's points, (x, y, z, dx) per point. */
  std::vector<double> pack_local(std::span<const double> xyz) const;
  void unpack(const std::vector<double>& packed);

  const mpi::Comm& comm_;
  const SolverPlugin& solver_;
  int dim_;
  int n_local_ = 0;
  int* index_ = nullptr;    ///< 1-based node numbers (solver memory)
  double* dx_local_ = nullptr;  ///< spacing (solver memory)
  std::vector<double> x_, y_, z_, dx_;
};

}  // namespace wake3d
