/**
 * \file   config.hpp
 * \brief  Driver options read from input.wake3d.
 *
 * The keys and their meaning are the same as in the original C driver. The
 * options in RuntimeOptions may be changed while the run is going: the input
 * file is re-read when it is modified.
 */
#pragma once

#include <array>
#include <filesystem>
#include <limits>
#include <string>
#include <vector>

#include "wake3d/input_file.hpp"

namespace wake3d {

/** TIOGA verbosity bits (tioga_setverbosity_). */
namespace overset_mask {
inline constexpr int stat_output = 1 << 0;    ///< total receptors/holes
inline constexpr int stat_holemap = 1 << 1;   ///< adaptive hole map stats
inline constexpr int time_register = 1 << 2;  ///< register grid data timing
inline constexpr int time_profile = 1 << 3;   ///< mesh profile timing
inline constexpr int time_conn = 1 << 4;      ///< connectivity timing
inline constexpr int time_connhigh = 1 << 5;  ///< high-order connectivity timing
inline constexpr int time_update = 1 << 6;    ///< data update timing
inline constexpr int all = (1 << 7) - 1;
}  // namespace overset_mask

/** "Never": an interval or step count larger than any run. */
inline constexpr int kNever = std::numeric_limits<int>::max();

struct RuntimeOptions {
  int regrid_interval = 10000000;
  int plot_interval = 10000000;
  int number_time_steps = 10000000;
  int ncyc = 25;                ///< near-body sub-iterations per step
  bool variable_ncyc = false;   ///< raise ncyc while the near-body is faster than the off-body
  int overset_verbose = 0;      ///< overset_mask bits
  /** group_timing_groups: which groups print their own timing lines (the
   *  per-solver summary lines are always printed). Default: every group while
   *  there are at most kGroupTimingAuto groups, none above. */
  enum class GroupTiming { Auto, All, None, List };
  GroupTiming group_timing = GroupTiming::Auto;
  std::vector<int> group_timing_list;  ///< the groups, for GroupTiming::List
};
inline constexpr int kGroupTimingAuto = 16;

/** A sliding interface between two bodies, each named by its group, its body
 *  tag in that group's solver and the solver's id of the sliding boundary. */
enum class SlidingMode : int { Abutting = 0, Overlap = 1 };
struct SlidingSideSpec {
  int group = -1;
  int body = 0;
  int id = 0;
};
struct SlidingInterfaceSpec {
  SlidingMode mode = SlidingMode::Overlap;
  int layers = 1;  ///< band receptor layers on each side (overlap mode)
  int master = 1;  ///< master side (1 or 2)
  std::array<SlidingSideSpec, 2> side{};
};

struct GroupSpec {
  int solver_id = 0;
  int nprocs = 0;
  std::string name;  ///< optional, for the log: group<g>: <solver> <ranks> "turbine 1, blade 1"
};

/** Default donor search tolerance of a composite body. (The C driver's 1e-6 is too
 *  tight for a shared boundary that is even to single precision only.) */
inline constexpr double kCompositeSearchTol = 1.0e-5;

/** A composite body: groups whose meshes abut (share a boundary) and together
 *  form one body, for example a tower standing on the off-body ground. TIOGA
 *  searches their cells with a wider tolerance, so points on the shared
 *  boundary find donors, and does not report their wall nodes as holes. */
struct CompositeSpec {
  std::vector<int> groups;     ///< groups of the body
  std::vector<int> dominance;  ///< per group: 1 = its cells always win as donors
  double search_tol = kCompositeSearchTol;
};

/** A group whose meshes' wall ends in the ground, open there (a tower on terrain). */
struct BuriedBaseSpec {
  int group = 0;
  int direction = 0;   ///< coordinate axis into the ground: -3 is down in z
  double depth = 0.0;  ///< how far the wall goes below the ground, at least, all around (0: TIOGA finds it)
};

struct Config {
  std::filesystem::path input_file;  ///< absolute path (the run changes into group directories)

  int dim = 3;
  int nfield = 5;  ///< solution fields exchanged per point (default dim+2)
  std::vector<GroupSpec> groups;
  std::vector<CompositeSpec> composites;  ///< abutting-mesh bodies (empty: none)
  std::vector<BuriedBaseSpec> buried_bases;  ///< bodies that go into the ground (empty: none)
  std::vector<std::string> solver_libs;  ///< indexed by solver id
  std::string tioga_lib;
  std::string insitu_lib;  ///< optional in-situ library (empty: off)
  std::filesystem::path insitu_input;  ///< in-situ input file, absolute (default input.insitu
                                       ///< next to the input file)

  int restart_counter = 0;
  int atm_group = -1;
  int off_body_group = -1;
  bool spin_test = false;
  bool mesh_motion = false;
  bool regrid_surface = false;
  bool solver_shutdown = true;  ///< call driver_interface_shutdown at the end, if the solver has it

  /** overset_exchange: face (high-order grids receive at the flux points of
   *  their overset faces) or volume (at all solution points of their receptor cells). */
  bool face_exchange = false;

  /** overset_coupling: how the grids are coupled in time over a step (a window).
   *    lagged       one exchange at its start; the received data stay constant (first order)
   *    extrapolate  the solutions at the last window starts are exchanged, and every
   *                 solver extrapolates them to the times of its own stages
   *    iterate      as extrapolate, and then the window is repeated with the solution at
   *                 its end as well: interpolation */
  enum class Coupling { Lagged, Extrapolate, Iterate };
  Coupling coupling = Coupling::Lagged;
  int time_samples = 2;       ///< overset_time_samples: solutions in time each received value is made from
  int window_iterations = 0;  ///< overset_window_iterations: repetitions of every window (iterate: 1 or more)

  RuntimeOptions runtime;
  std::vector<SlidingInterfaceSpec> sliding;  ///< number_sliding_interfaces, sliding0, sliding1, ...

  /** This rank's group and its per-group options. */
  int group = -1;
  std::array<double, 3> translation{0.0, 0.0, 0.0};
  bool receptor_only = false;
  bool time_accurate = true;
  /** window_repeat<g>: 0 keeps the group's first result when windows are repeated; only
   *  the other groups (implicit ones, that continue their iterations) repeat them. */
  bool window_repeat = true;
  /** overset_coupling<g>: lagged keeps the group's receptors at the values of the
   *  start of a step, as the lagged coupling does, while the other groups
   *  extrapolate or iterate (the exchange itself is the same for all). */
  bool receive_lagged = false;
  /** accept_turbulence<g>: 1 gives the group's receptors the turbulence
   *  variables of donors that run the same model. */
  bool accept_turbulence = false;
  /** turbulence_value<g>: the values for receptors whose donor has none of them
   *  (empty: they keep their own). */
  std::vector<double> turbulence_value;
  /** restart_replicate_transform<g>: 1 makes the solver apply its replicate (placement)
   *  transform to the coordinates read from a restart file, so on a restart
   *  the file gives the change from the restarted position (e.g. the next
   *  angle of an alpha sweep). Off when the keyword is absent: the restarted
   *  coordinates are left as they are, to continue a run with the same
   *  transform (needed for a moving mesh). */
  bool restart_replicate = false;

  const std::string& solver_lib() const { return solver_libs.at(groups.at(group).solver_id); }

  /** Reads every option. \p world_rank picks this rank's group. Collective
   *  errors are thrown for bad input. On the root rank, unknown keys are
   *  reported. */
  static Config load(const InputFile& in, const std::filesystem::path& path, int world_rank,
                     int world_size);
  /** Re-reads the options that may change during a run. */
  void reload_runtime(const InputFile& in);

  /** Prints the optional inputs (root only). */
  void print_options() const;
};

/** Reads the overset verbosity keys. */
int read_overset_verbose(const InputFile& in);

}  // namespace wake3d
