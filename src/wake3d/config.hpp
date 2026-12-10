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
};

struct GroupSpec {
  int solver_id = 0;
  int nprocs = 0;
};

/** Default donor search tolerance of a composite body (the C driver's value). */
inline constexpr double kCompositeSearchTol = 1.0e-6;

/** A composite body: groups whose meshes abut (share a boundary) and together
 *  form one body, for example a tower standing on the off-body ground. TIOGA
 *  searches their cells with a wider tolerance, so points on the shared
 *  boundary find donors, and does not report their wall nodes as holes. */
struct CompositeSpec {
  std::vector<int> groups;     ///< groups of the body
  std::vector<int> dominance;  ///< per group: 1 = its cells always win as donors
  double search_tol = kCompositeSearchTol;
};

struct Config {
  std::filesystem::path input_file;  ///< absolute path (the run changes into group directories)

  int dim = 3;
  int nfield = 5;  ///< solution fields exchanged per point (default dim+2)
  std::vector<GroupSpec> groups;
  std::vector<CompositeSpec> composites;  ///< abutting-mesh bodies (empty: none)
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

  RuntimeOptions runtime;

  /** This rank's group and its per-group options. */
  int group = -1;
  std::array<double, 3> translation{0.0, 0.0, 0.0};
  bool receptor_only = false;
  bool time_accurate = true;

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
