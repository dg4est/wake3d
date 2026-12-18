#include "wake3d/driver.hpp"

#include <algorithm>
#include <array>
#include <cstdio>
#include <cstdlib>
#include <string>
#include <system_error>
#include <vector>

#include "wake3d/igbp.hpp"
#include "wake3d/insitu_plugin.hpp"
#include "wake3d/log.hpp"
#include "wake3d/overset.hpp"
#include "wake3d/solver_plugin.hpp"
#include "wake3d/surface_regrid.hpp"
#include "wake3d/tioga_plugin.hpp"

namespace wake3d {
namespace {

/** Max over all ranks of each phase time, on the root. */
template <std::size_t N>
std::array<double, N> max_times(const mpi::Comm& comm, std::array<double, N> t) {
  std::array<double, N> out{};
  MPI_Reduce(t.data(), out.data(), static_cast<int>(N), MPI_DOUBLE, MPI_MAX, 0, comm.get());
  return out;
}

/**
 * Phases separated by barriers, timed as the C driver timed them: a phase
 * starts when every rank has finished the one before, so its time is the
 * slowest rank's work in it, not time spent waiting for other ranks to
 * arrive. A rank's wait is the time it spent in the barrier closing a phase:
 * the time it had no work while slower ranks finished theirs.
 */
template <std::size_t N>
class Phases {
 public:
  explicit Phases(const mpi::Comm& comm) : comm_(comm) {
    comm_.barrier();
    start_ = mpi::wtime();
  }
  /** Collective: ends the current phase. */
  void end() {
    const double done = mpi::wtime();
    comm_.barrier();
    const double now = mpi::wtime();
    time_[n_] = now - start_;
    wait_[n_] = now - done;
    start_ = now;
    ++n_;
  }
  /** Collective. On the root: each phase's time (max over ranks) and the
   *  min/max over ranks of the wait. */
  void reduce(std::array<double, N>& time, std::array<double, N>& wait_min, std::array<double, N>& wait_max) const {
    std::array<double, 2 * N> in{}, out{};
    for (std::size_t i = 0; i < N; ++i) {
      in[i] = time_[i];
      in[N + i] = wait_[i];
    }
    MPI_Reduce(in.data(), out.data(), static_cast<int>(2 * N), MPI_DOUBLE, MPI_MAX, 0, comm_.get());
    MPI_Reduce(wait_.data(), wait_min.data(), static_cast<int>(N), MPI_DOUBLE, MPI_MIN, 0, comm_.get());
    for (std::size_t i = 0; i < N; ++i) {
      time[i] = out[i];
      wait_max[i] = out[N + i];
    }
  }

 private:
  const mpi::Comm& comm_;
  double start_ = 0.0;
  std::size_t n_ = 0;
  std::array<double, N> time_{}, wait_{};
};

std::filesystem::file_time_type mtime(const std::filesystem::path& p) {
  std::error_code ec;
  const auto t = std::filesystem::last_write_time(p, ec);
  if (ec) throw Error("cannot stat " + p.string() + ": " + ec.message());
  return t;
}

}  // namespace

Driver::Driver(int argc, char** argv) : world_(mpi::Comm::world()) {
  log::set_rank(world_.rank());
  comm_ = world_.dup();
  initialize(argc < 2 ? std::filesystem::path("input.wake3d") : std::filesystem::path(argv[1]));
}

Driver::~Driver() { shutdown(); }

void Driver::shutdown() noexcept {
  // the visualization and TIOGA keep pointers into the coupler's arrays and
  // the solvers' memory: free them first, then the solvers, then close the
  // libraries
  insitu_.reset();
  surface_.reset();
  igbp_.reset();
  if (tioga_) tioga_->destroy();
  overset_.reset();
  if (solver_ && cfg_.solver_shutdown) solver_->shutdown();
  tioga_.reset();
  solver_.reset();
}

void Driver::initialize(const std::filesystem::path& input) {
  const InputFile in = InputFile::read_collective(input, comm_);
  cfg_ = Config::load(in, input, world_.rank(), world_.size());
  if (comm_.is_root()) input_mtime_ = mtime(cfg_.input_file);
  cfg_.print_options();

  group_comm_ = world_.split(cfg_.group, world_.rank());
  roots_ = world_.split(group_comm_.is_root() ? 0 : 1, world_.rank());
  off_body_group_ = (cfg_.off_body_group == cfg_.group);
  off_body_mode_ = comm_.any(off_body_group_);
  atm_group_ = (cfg_.atm_group == cfg_.group);
  atm_mode_ = comm_.any(atm_group_);

  solver_ = std::make_unique<SolverPlugin>(cfg_.solver_lib());
  tioga_ = std::make_unique<TiogaPlugin>(cfg_.tioga_lib);
  if (!cfg_.insitu_lib.empty()) insitu_ = std::make_unique<InsituPlugin>(cfg_.insitu_lib, comm_, cfg_.insitu_input);

  // each group runs in its own directory (group0, group1, ...)
  const auto dir = log::format("group%d", cfg_.group);
  std::error_code ec;
  std::filesystem::current_path(dir, ec);
  if (ec && group_comm_.is_root()) log::rank_warn("cannot enter %s: %s", dir.c_str(), ec.message().c_str());

  solver_->initialize_group_mpi(group_comm_.get());
  tioga_->init(world_.get(), cfg_.dim);
  tioga_->set_verbosity(cfg_.runtime.overset_verbose);
  if (!solver_->set_restart_replicate(cfg_.restart_replicate) && cfg_.restart_replicate &&
      group_comm_.is_root()) {
    log::rank_warn("restart_replicate_transform%d: 1 ignored: solver %s has no driver_interface_set_restart_replicate",
                   cfg_.group, solver_->name().c_str());
  }
  solver_->initialize();

  // the solver must work in the input dimension
  const int solver_dim = solver_->dimension();
  if (!comm_.all(solver_dim == cfg_.dim)) {
    if (solver_dim != cfg_.dim) {
      log::rank_error("solver %s is %dD, input dimension is %d%s", solver_->name().c_str(), solver_dim,
                      cfg_.dim,
                      solver_->has_mesh_interface() ? ""
                                                    : " (2D needs driver_interface_get_mesh/get_cells/get_pointers)");
    }
    throw Error("solver dimension mismatch", true);
  }

  if (cfg_.coupling != Config::Coupling::Lagged) {
    if (!comm_.all(solver_->has_time_samples())) {
      if (!solver_->has_time_samples() && group_comm_.is_root()) {
        log::rank_error("overset_coupling: solver %s has no driver_interface_set_time_samples/_send_samples/"
                        "_receive_samples/_repeat_window", solver_->name().c_str());
      }
      throw Error("a solver cannot couple in time", true);
    }
    if (!tioga_->has_samples()) throw Error("overset_coupling needs a TIOGA with tioga_dataupdate_samples_", true);
    if (!tioga_->has_levels() && cfg_.time_samples > 1)
      log::info(" [wake3d] overset_coupling: this TIOGA has no tioga_dataupdate_levels_: receptor nodes in donor "
                "stencils (near a buried base) pass the receiver's own data back extrapolated");
    solver_->set_time_samples(cfg_.time_samples, cfg_.window_iterations > 0);
  }

  const MeshView mesh = solver_->mesh(cfg_.dim);

  // a body tag unique over all groups
  if (mesh.body_tag < 1) log::rank_warn("solver %s body tag %d is not 1-based", solver_->name().c_str(), mesh.body_tag);
  const int max_tag = comm_.max(mesh.body_tag);
  if (max_tag > 20) {
    log::warn("many body tags (%d): TIOGA's hole map will over-allocate; use fewer replicates", max_tag);
  }

  // composite bodies (abutting meshes): every mesh of the listed groups, by its
  // global body tag; registered on every rank before TIOGA's first preprocess
  if (!cfg_.composites.empty()) {
    tioga_->set_number_composite_bodies(static_cast<int>(cfg_.composites.size()));
    for (std::size_t b = 0; b < cfg_.composites.size(); ++b) {
      const CompositeSpec& spec = cfg_.composites[b];
      std::vector<int> tags, dom;
      for (std::size_t i = 0; i < spec.groups.size(); ++i) {
        for (int t = 1; t <= max_tag; ++t) {
          tags.push_back(spec.groups[i] * max_tag + t);
          dom.push_back(spec.dominance[i]);
        }
      }
      tioga_->register_composite_body(static_cast<int>(b), tags, dom, spec.search_tol);
    }
  }

  // bodies that go into the ground: every mesh of the group, on every rank
  for (const BuriedBaseSpec& spec : cfg_.buried_bases) {
    for (int t = 1; t <= max_tag; ++t) tioga_->set_buried_base(spec.group * max_tag + t, spec.direction, spec.depth);
  }

  OversetSettings s;
  s.dim = cfg_.dim;
  s.nfield = cfg_.nfield;
  s.translation = cfg_.translation;
  s.global_body_tag = cfg_.group * max_tag + mesh.body_tag;
  s.off_body_group = off_body_group_;
  s.atm_group = atm_group_;
  s.atm_mode = atm_mode_;
  s.high_order_group = mesh.is_high_order();
  s.high_order_mode = comm_.any(s.high_order_group);
  s.face_exchange = cfg_.face_exchange;
  s.receptor_only = cfg_.receptor_only;
  s.accept_turbulence = cfg_.accept_turbulence;
  s.turbulence_value = cfg_.turbulence_value;
  s.time_samples = cfg_.coupling == Config::Coupling::Lagged ? 1 : cfg_.time_samples;
  s.receive_lagged = cfg_.receive_lagged;
  if (cfg_.receive_lagged && group_comm_.is_root()) {
    log::print("   Grp[%4d][%8s] overset_coupling%d: lagged (its receptors keep the values at the start of a step)%s",
               cfg_.group, solver_->name().c_str(), cfg_.group, group_label(cfg_.group, "   ").c_str());
  }
  s.group = cfg_.group;
  s.sliding = cfg_.sliding;
  overset_ = std::make_unique<OversetCoupler>(comm_, *tioga_, *solver_, s);
  if (cfg_.restart_counter && s.time_samples > 1) {
    // as many as every solver has: the first step then extrapolates as it would have without the restart
    const int restored = std::max(comm_.min(solver_->restored_time_samples()), 0);
    overset_->set_restored_windows(std::min(restored, s.time_samples - 1));
    log::info(" [wake3d] overset_coupling: restart with %d earlier solution%s%s", restored, restored == 1 ? "" : "s",
              restored ? "" : " (a solver has none in its restart files: the first step is lagged)");
  }
  overset_->set_mesh(mesh);

  igbp_ = std::make_unique<IgbpGather>(comm_, *solver_, cfg_.dim);
  igbp_->fetch_local();

  if (cfg_.regrid_surface) {
    surface_ = std::make_unique<SurfaceRegrid>(comm_, *tioga_, *solver_, cfg_.dim, off_body_group_);
    surface_->check();
  }

  // atmospheric runs start from a connectivity with forced resolutions
  if (!cfg_.restart_counter && atm_mode_) {
    overset_->register_and_connect(true);
    solver_->real2ghost();
    overset_->data_update();
  }

  // a restart's solver knows before its first regrid that it receives at faces (asking for the
  // callbacks tells it): dg4est then keeps cells with and without a current solution apart,
  // as in the regrids of the run before
  if (cfg_.restart_counter && s.face_exchange && s.high_order_group) {
    SolverPlugin::CountFacesFn* count = nullptr;
    SolverPlugin::GetFacesFn* get = nullptr;
    SolverPlugin::SetFaceValuesFn* set = nullptr;
    SolverPlugin::CellsWithDataFn* data = nullptr;
    solver_->face_callbacks(count, get, set, data);
  }

  // dg4est builds its tree from the full gather on the first pass; a restart
  // (whose tree already exists) can use the overlap maps
  regrid(cfg_.restart_counter > 0);
}

void Driver::run() { cfg_.spin_test ? spin_test() : time_loop(); }

void Driver::output_solution(int index) {
  const double t1 = mpi::wtime();
  solver_->output_solution(index);
  const double t2 = mpi::wtime();
  const auto [group_max, rank] = slowest_in_group(t2 - t1);
  report_group_times("OUTPUT", group_max, rank, 0.0, false);
}

std::pair<double, int> Driver::slowest_in_group(double seconds) const {
  struct {
    double seconds;
    int rank;
  } in{seconds, world_.rank()}, slowest{seconds, world_.rank()};
  MPI_Reduce(&in, &slowest, 1, MPI_DOUBLE_INT, MPI_MAXLOC, 0, group_comm_.get());
  return {slowest.seconds, slowest.rank};
}

std::string Driver::group_label(int group, const char* lead) const {
  const std::string& name = cfg_.groups.at(group).name;
  return name.empty() ? std::string() : log::format("%s\"%s\"", lead, name.c_str());
}

bool Driver::prints_group_lines(int group) const {
  const RuntimeOptions& rt = cfg_.runtime;
  switch (rt.group_timing) {
    case RuntimeOptions::GroupTiming::All: return true;
    case RuntimeOptions::GroupTiming::None: return false;
    case RuntimeOptions::GroupTiming::List:
      return std::find(rt.group_timing_list.begin(), rt.group_timing_list.end(), group) !=
             rt.group_timing_list.end();
    case RuntimeOptions::GroupTiming::Auto: break;
  }
  return static_cast<int>(cfg_.groups.size()) <= kGroupTimingAuto;
}

void Driver::report_group_times(const char* label, double seconds, int slowest_rank, double wait, bool with_wait) {
  if (!group_comm_.is_root()) return;
  // one record per group, gathered on the world root (rank 0 of the roots),
  // which prints every line: lines of different ranks would interleave
  struct Record {
    double seconds, wait;
    int group, rank;
    char name[16];
  };
  Record mine{seconds, wait, cfg_.group, slowest_rank, {}};
  std::snprintf(mine.name, sizeof(mine.name), "%s", solver_->name().c_str());
  std::vector<Record> all(roots_.is_root() ? roots_.size() : 0);
  MPI_Gather(&mine, sizeof(Record), MPI_BYTE, all.data(), sizeof(Record), MPI_BYTE, 0, roots_.get());
  if (!roots_.is_root()) return;
  std::sort(all.begin(), all.end(), [](const Record& a, const Record& b) { return a.group < b.group; });
  // the groups' own lines (group_timing_groups), in group order
  for (const Record& r : all) {
    if (!prints_group_lines(r.group)) continue;
    const std::string named = group_label(r.group, "   ");
    if (with_wait) {
      log::print("   Grp[%4d][%8s] %s: %f   WAIT: %f%s", r.group, r.name, label, r.seconds, r.wait, named.c_str());
    } else {
      log::print("   Grp[%4d][%8s] %s: %f%s", r.group, r.name, label, r.seconds, named.c_str());
    }
  }
  // solvers in the order of their first group
  std::vector<std::string> names;
  for (const Record& r : all)
    if (std::find(names.begin(), names.end(), r.name) == names.end()) names.push_back(r.name);
  for (const std::string& name : names) {
    const Record* slow = nullptr;
    const Record* fast = nullptr;
    double sum = 0, wait_sum = 0, wait_min = 0, wait_max = 0;
    int n = 0;
    for (const Record& r : all) {
      if (name != r.name) continue;
      if (!slow || r.seconds > slow->seconds) slow = &r;
      if (!fast || r.seconds < fast->seconds) fast = &r;
      wait_min = n ? std::min(wait_min, r.wait) : r.wait;
      wait_max = n ? std::max(wait_max, r.wait) : r.wait;
      sum += r.seconds;
      wait_sum += r.wait;
      n++;
    }
    std::string line = log::format("   %s %8s: %5d group%s, slowest Grp[%4d]%s (rank %6d) %f, fastest Grp[%4d]%s %f, mean %f",
                                   label, name.c_str(), n, n == 1 ? " " : "s", slow->group,
                                   group_label(slow->group, " ").c_str(), slow->rank, slow->seconds, fast->group,
                                   group_label(fast->group, " ").c_str(), fast->seconds, sum / n);
    if (with_wait) line += log::format("   WAIT: min %f mean %f max %f", wait_min, wait_sum / n, wait_max);
    log::print("%s", line.c_str());
  }
}

void Driver::insitu_step(int index, bool final_step) {
  if (!insitu_) return;
  Phases<1> phases(comm_);
  insitu_->execute(index, final_step);
  phases.end();
  std::array<double, 1> t{}, wmin{}, wmax{};
  phases.reduce(t, wmin, wmax);
  insitu_time_ += t[0];
  log::info(" [wake3d] INSITU:  %f   %f / %f (sec, wait min/max over ranks)", t[0], wmin[0], wmax[0]);
}

void Driver::check_input_file() {
  int changed = 0;
  if (comm_.is_root()) {
    const auto t = mtime(cfg_.input_file);
    changed = (t != input_mtime_) ? 1 : 0;
    input_mtime_ = t;
  }
  comm_.bcast(changed);
  if (!changed) return;

  log::info("\n[wake3d]\x1B[1;33m INPUT FILE CHANGED! Rereading...\x1B[0m");
  const InputFile in = InputFile::read_collective(cfg_.input_file, comm_);
  cfg_.reload_runtime(in);
  tioga_->set_verbosity(cfg_.runtime.overset_verbose);
  cfg_.print_options();
}

void Driver::refresh_mesh() { overset_->set_mesh(solver_->mesh(cfg_.dim)); }

void Driver::regrid(bool efficient) {
  // where the grids are now: they moved in the step since the last connectivity (a restart
  // has read these positions, and must refine the same places)
  if (cfg_.mesh_motion) overset_->update_coordinates();

  // barriers between the phases, as in the C driver: each phase's time is its
  // own work, not the wait for ranks still busy in the phase before
  Phases<4> phases(comm_);
  int nquery = 0;
  if (cfg_.regrid_surface) {
    surface_->prepare(overset_->mesh(), overset_->coordinates());
    phases.end();
    nquery = surface_->run();
  } else {
    const auto xyz = overset_->coordinates();
    if (efficient) {
      overset_->search().build_maps(xyz, overset_->cell_boxes());
      const double t0 = MPI_Wtime();
      igbp_->gather_overlapping(xyz, overset_->search());
      if (std::getenv("WAKE3D_PROFILE_IGBP")) {
        // slowest rank of each part of the IGBP phase
        const auto& p = overset_->search().profile();
        double mine[6] = {p[0], p[1], p[2], MPI_Wtime() - t0, p[3], static_cast<double>(igbp_->count())};
        double most[6];
        MPI_Allreduce(mine, most, 6, MPI_DOUBLE, MPI_MAX, comm_.get());
        log::info(" [wake3d] IGBP parts, slowest rank: boxes %f, intersection %f (at most %.0f boxes), "
                  "discovery %f, gather %f (at most %.0f points)",
                  most[0], most[1], most[4], most[2], most[3], most[5]);
      }
    } else {
      igbp_->gather_all(xyz);
    }
    phases.end();
    igbp_->regrid();
  }
  phases.end();
  refresh_mesh();
  overset_->register_and_connect(false);
  phases.end();
  if (insitu_) insitu_->set_mesh(overset_->mesh(), cfg_.nfield, cfg_.group, cfg_.translation, solver_->name());
  phases.end();

  std::array<double, 4> t{}, wmin{}, wmax{};
  phases.reduce(t, wmin, wmax);
  if (insitu_) insitu_time_ += t[3];
  log::line_break();
  log::info(" [wake3d] REGRID/OVERSET TIMINGS (sec):         wait min/max over ranks");
  if (cfg_.regrid_surface) {
    log::info("          SURFACE: %f   %f / %f", t[0], wmin[0], wmax[0]);
    log::info("          REGRID:  %f   %f / %f (%d surface queries)", t[1], wmin[1], wmax[1], nquery);
  } else {
    log::info("          IGBP:    %f   %f / %f", t[0], wmin[0], wmax[0]);
    log::info("          REGRID:  %f   %f / %f", t[1], wmin[1], wmax[1]);
  }
  log::info("          OVERSET: %f   %f / %f", t[2], wmin[2], wmax[2]);
  if (insitu_) log::info("          INSITU:  %f   %f / %f (in-situ mesh)", t[3], wmin[3], wmax[3]);
}

void Driver::reconnect_moving_mesh() {
  Phases<1> phases(comm_);
  overset_->update_coordinates();
  overset_->register_and_connect(false);
  phases.end();
  std::array<double, 1> t{}, wmin{}, wmax{};
  phases.reduce(t, wmin, wmax);
  log::info(" [wake3d] MESH MOTION OVERSET: %f (sec)", t[0]);
}

void Driver::time_step() {
  solver_->real2ghost();
  if (cfg_.coupling == Config::Coupling::Lagged) {
    overset_->data_update();
  } else {
    overset_->data_update_window_start();
  }
  solve();

  // repeat the step with the solutions at its end
  for (int k = 0; k < cfg_.window_iterations; ++k) {
    solver_->real2ghost();
    overset_->data_update_window_end();
    if (cfg_.window_repeat) solver_->repeat_window();
    solve(cfg_.window_repeat);
  }
}

void Driver::solve(bool active) {
  comm_.barrier();  // as in the C driver: every group starts the solve together

  const double t1 = mpi::wtime();
  if (active) solver_->update(cfg_.time_accurate, cfg_.runtime.ncyc + ncyc_increase_);
  const double t_done = mpi::wtime();
  comm_.barrier();  // every group has finished
  const double wtime = t_done - t1;
  const double wait = mpi::wtime() - t_done;  // this rank's idle time

  // a group's SOLVER time is its slowest rank's; its WAIT is the time from
  // that rank finishing to the slowest group finishing (the group's minimum)
  const auto [group_max, slowest_rank] = slowest_in_group(wtime);
  const double group_wait = -group_comm_.reduce_max_to_root(-wait);
  report_group_times("SOLVER", group_max, slowest_rank, group_wait, true);

  if (!cfg_.runtime.variable_ncyc) return;
  // raise ncyc while the near-body solvers take less time than the off-body
  // (assumes every near-body group does the same work)
  std::array<double, 2> local{off_body_group_ ? wtime : 0.0, off_body_group_ ? 0.0 : wtime};
  std::array<double, 2> global{};
  MPI_Allreduce(local.data(), global.data(), 2, MPI_DOUBLE, MPI_MAX, comm_.get());
  if (global[1] < 0.9 * global[0]) ++ncyc_increase_;
}

void Driver::time_step_nearbody_move() {
  solver_->real2ghost();
  overset_->data_update();
  comm_.barrier();
  if (!off_body_group_) solver_->update(true, 0);
}

void Driver::time_loop() {
  int index = cfg_.restart_counter;
  // the step whose solution was last written: a restart's own step already has
  // its files, so the end of the run never rewrites them
  int last_written = cfg_.restart_counter;
  log::line_break();
  if (!cfg_.restart_counter) output_solution(index);
  insitu_step(index, false);
  ++index;
  comm_.barrier();
  log::line_break_set();

  const double ts = mpi::wtime();
  for (int i = 1; i <= cfg_.runtime.number_time_steps && i < kNever; ++i, ++index) {
    const double t1 = mpi::wtime();
    // a restart also shows the global step: the run's step / the simulation's
    if (cfg_.restart_counter) {
      log::info(" [wake3d]   Time Step: %7d/%d  --sec--", i, index);
    } else {
      log::info(" [wake3d]   Time Step: %7d  --sec--", i);
    }

    check_input_file();
    time_step();

    if (i % cfg_.runtime.plot_interval == 0) {
      output_solution(index);
      last_written = index;
    }
    insitu_step(index, i == cfg_.runtime.number_time_steps);

    if (i % cfg_.runtime.regrid_interval == 0) {
      regrid(true);  // also refreshes the coordinates and the connectivity
    } else if (cfg_.mesh_motion) {
      reconnect_moving_mesh();
    }

    comm_.barrier();  // as in the C driver: the step ends together on every rank
    const auto t = max_times<1>(comm_, {mpi::wtime() - t1});
    log::line_break();
    if (cfg_.restart_counter) {
      log::info(" Step: %d/%d, cpu time (sec): %f", i, index, t[0]);
    } else {
      log::info(" Step: %d, cpu time (sec): %f", i, t[0]);
    }
    log::line_break_set();
  }
  const auto t = max_times<1>(comm_, {mpi::wtime() - ts});
  log::info(" [wake3d] Time-stepping runtime (%d steps): %f sec (%f hrs)", cfg_.runtime.number_time_steps,
            t[0], t[0] / 3600.0);
  if (insitu_) {
    log::info(" [wake3d] In-situ visualization: %f sec (%.1f%% of time stepping)", insitu_time_,
              t[0] > 0.0 ? 100.0 * insitu_time_ / t[0] : 0.0);
  }
  // the final solution, numbered by the last step taken (index is one past it),
  // unless that step's output was already written by plot_interval
  const int last_step = index - 1;
  if (last_step != last_written) output_solution(last_step);
}

void Driver::spin_test() {
  int index = 0;
  int last_written = 0;
  output_solution(index);
  insitu_step(index++, false);
  for (int i = 1; i <= cfg_.runtime.number_time_steps && i < kNever; ++i, ++index) {
    log::info(" [wake3d] Time step: %d", i);
    time_step_nearbody_move();
    if (i % cfg_.runtime.plot_interval == 0) {
      output_solution(index);
      last_written = index;
    }
    insitu_step(index, i == cfg_.runtime.number_time_steps);
    if (i % cfg_.runtime.regrid_interval == 0) {
      regrid(true);
    } else if (cfg_.mesh_motion) {
      reconnect_moving_mesh();
    }
  }
  const int last_step = index - 1;
  if (last_step != last_written) output_solution(last_step);
}

}  // namespace wake3d
