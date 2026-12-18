/**
 * \file   overset.hpp
 * \brief  Overset coupling of this rank's grid through TIOGA.
 */
#pragma once

#include <array>
#include <memory>
#include <vector>

#include "wake3d/config.hpp"
#include "wake3d/mesh.hpp"
#include "wake3d/mpi.hpp"
#include "wake3d/p4est_search.hpp"
#include "wake3d/turbulence.hpp"

namespace wake3d {

class SolverPlugin;
class TiogaPlugin;

struct OversetSettings {
  int dim = 3;
  int nfield = 5;
  std::array<double, 3> translation{0.0, 0.0, 0.0};
  int global_body_tag = 0;
  bool off_body_group = false;    ///< this rank is in the off-body group
  bool atm_group = false;         ///< this rank is in the atmospheric group
  bool atm_mode = false;          ///< some group is atmospheric
  bool high_order_group = false;  ///< this rank's solver is high order
  bool high_order_mode = false;   ///< some solver is high order
  bool face_exchange = false;     ///< high-order grids receive at their overset faces
  bool receptor_only = false;
  bool accept_turbulence = false;        ///< this rank's receptors take turbulence variables
  std::vector<double> turbulence_value;  ///< for receptors whose donor has none
  int group = -1;                            ///< this rank's group
  int time_samples = 1;                       ///< coupling in time: solutions exchanged at a window's start
  bool receive_lagged = false;                ///< this group's receptors keep the values at a window's start
  std::vector<SlidingInterfaceSpec> sliding;  ///< sliding interfaces of the run
};

class OversetCoupler {
 public:
  OversetCoupler(const mpi::Comm& comm, const TiogaPlugin& tioga, const SolverPlugin& solver,
                 OversetSettings settings);

  /** Takes a new mesh from the solver (after initialization or a regrid) and
   *  translates its coordinates. */
  void set_mesh(const MeshView& mesh);
  /** The solver moved its nodes: refreshes the translated coordinates in place
   *  (TIOGA keeps a pointer to them). */
  void update_coordinates();

  /** Registers the grid with TIOGA and computes the overset connectivity.
   *  \p user_resolution: the initialization pass of an atmospheric run, where
   *  every node and cell gets a huge resolution so that TIOGA connects. */
  void register_and_connect(bool user_resolution);
  /** Exchanges the solution, and the turbulence variables groups ask for,
   *  between the grids. */
  void data_update();
  /** Coupling in time: exchanges the solutions at the starts of this window and of those
   *  before (the donors keep them), as many as OversetSettings::time_samples, and the
   *  turbulence variables of now. */
  void data_update_window_start();
  /** Coupling in time: after a restart, the solvers have the solutions at the starts of the
   *  last \p n windows. */
  void set_restored_windows(int n) { window_starts_ = n; }
  /** Coupling in time: exchanges the solution that every grid reached at the window's end. */
  void data_update_window_end();

  const MeshView& mesh() const { return mesh_; }
  std::span<const double> coordinates() const { return xyz_; }
  /** Off-body ranks: the box of every cell, lo(dim) then hi(dim); else empty. */
  std::vector<double> cell_boxes() const;
  P4estSearch& search() { return *search_; }
  const OversetSettings& settings() const { return s_; }

 private:
  void translate();
  void compress_atmospheric_grid();
  void amr_bounding_box(std::array<double, 3>& lo, std::array<double, 3>& hi, double& dx) const;
  void set_resolutions(bool user_resolution);
  void register_grid(bool user_resolution);
  void register_sliding();
  void check_sliding() const;
  void report_sliding() const;

  const mpi::Comm& comm_;
  const TiogaPlugin& tioga_;
  const SolverPlugin& solver_;
  OversetSettings s_;
  MeshView mesh_;
  std::vector<double> xyz_;  ///< translated coordinates, dim per node
  std::vector<double> node_res_;
  std::vector<double> cell_res_;
  std::unique_ptr<P4estSearch> search_;
  TurbulenceExchange turbulence_;
  bool atm_compressed_ = false;
  int atm_nhex_ = 0;
  bool sliding_checked_ = false;
  int window_starts_ = 0;  ///< window starts of which the solvers have the solution
};

}  // namespace wake3d
