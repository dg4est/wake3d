/**
 * \file   driver.hpp
 * \brief  The wake3d driver: runs the flow solvers of every group in lockstep
 *         and couples their grids through TIOGA.
 */
#pragma once

#include <filesystem>
#include <memory>
#include <utility>

#include "wake3d/config.hpp"
#include "wake3d/mpi.hpp"

namespace wake3d {

class SolverPlugin;
class TiogaPlugin;
class OversetCoupler;
class IgbpGather;
class SurfaceRegrid;
class InsituPlugin;

class Driver {
 public:
  /** Reads the input, loads the libraries, initializes every solver and
   *  computes the first overset connectivity. MPI must be initialized. */
  Driver(int argc, char** argv);
  /** Frees TIOGA and the solvers (driver_interface_shutdown) and closes the
   *  libraries. */
  ~Driver();
  Driver(const Driver&) = delete;
  Driver& operator=(const Driver&) = delete;

  /** The time steps (or the spin test). */
  void run();

  const mpi::Comm& comm() const { return comm_; }

 private:
  void initialize(const std::filesystem::path& input);
  void time_loop();
  void spin_test();
  void time_step();
  void solve(bool active = true);  ///< one update of this rank's solver (if active), with the timings
  /** On the world root, in group order: the lines of the groups chosen by
   *  group_timing_groups, then per solver over its groups the slowest group with
   *  its slowest rank, the fastest group and the mean, and the WAIT range if
   *  with_wait. Call on every rank; seconds and slowest_rank: the group's, on its root. */
  void report_group_times(const char* label, double seconds, int slowest_rank, double wait, bool with_wait);
  bool prints_group_lines(int group) const;
  /** The group's name from its group<g> line in double quotes, after lead; empty if it has none. */
  std::string group_label(int group, const char* lead) const;  ///< the group's own timing lines are printed (group_timing_groups)
  /** The slowest rank of this group (world rank) and its time, on the group's root. */
  std::pair<double, int> slowest_in_group(double seconds) const;
  void time_step_nearbody_move();
  void check_input_file();
  void output_solution(int index);
  void refresh_mesh();
  void regrid(bool efficient);
  void reconnect_moving_mesh();
  void shutdown() noexcept;
  void insitu_step(int index, bool final_step);

  mpi::Comm world_;  ///< MPI_COMM_WORLD (handed to TIOGA)
  mpi::Comm comm_;   ///< a duplicate of world for the driver's own messages
  mpi::Comm group_comm_;
  mpi::Comm roots_;  ///< the groups' root ranks (color 0; the other ranks: color 1, unused)
  Config cfg_;
  std::filesystem::file_time_type input_mtime_{};

  bool off_body_group_ = false;
  bool off_body_mode_ = false;
  bool atm_group_ = false;
  bool atm_mode_ = false;
  int ncyc_increase_ = 0;
  double insitu_time_ = 0.0;  ///< in-situ visualization time of the run (root)

  std::unique_ptr<SolverPlugin> solver_;
  std::unique_ptr<TiogaPlugin> tioga_;
  std::unique_ptr<OversetCoupler> overset_;
  std::unique_ptr<IgbpGather> igbp_;
  std::unique_ptr<SurfaceRegrid> surface_;
  std::unique_ptr<InsituPlugin> insitu_;  ///< optional (insitu_so_file:)
};

}  // namespace wake3d
