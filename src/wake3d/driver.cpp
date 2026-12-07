#include "wake3d/driver.hpp"

#include <array>
#include <system_error>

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

  const MeshView mesh = solver_->mesh(cfg_.dim);

  // a body tag unique over all groups
  if (mesh.body_tag < 1) log::rank_warn("solver %s body tag %d is not 1-based", solver_->name().c_str(), mesh.body_tag);
  const int max_tag = comm_.max(mesh.body_tag);
  if (max_tag > 20) {
    log::warn("many body tags (%d): TIOGA's hole map will over-allocate; use fewer replicates", max_tag);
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
  s.receptor_only = cfg_.receptor_only;
  overset_ = std::make_unique<OversetCoupler>(comm_, *tioga_, *solver_, s);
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

  // dg4est builds its tree from the full gather on the first pass; a restart
  // (whose tree already exists) can use the overlap maps
  regrid(cfg_.restart_counter > 0);
}

void Driver::run() { cfg_.spin_test ? spin_test() : time_loop(); }

void Driver::output_solution(int index) {
  const double t1 = mpi::wtime();
  solver_->output_solution(index);
  const double t2 = mpi::wtime();
  if (group_comm_.is_root()) {
    log::print("   Grp[%4d][%8s] OUTPUT: %f", cfg_.group, solver_->name().c_str(), t2 - t1);
  }
}

void Driver::insitu_step(int index, bool final_step) {
  if (!insitu_) return;
  insitu_->execute(index, final_step);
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
  const double t1 = mpi::wtime();
  double t2 = 0.0, t3 = 0.0;
  int nquery = 0;
  if (cfg_.regrid_surface) {
    surface_->prepare(overset_->mesh(), overset_->coordinates());
    t2 = mpi::wtime();
    nquery = surface_->run();
  } else {
    const auto xyz = overset_->coordinates();
    if (efficient) {
      overset_->search().build_maps(xyz);
      igbp_->gather_overlapping(xyz, overset_->search());
    } else {
      igbp_->gather_all(xyz);
    }
    t2 = mpi::wtime();
    igbp_->regrid();
  }
  t3 = mpi::wtime();
  refresh_mesh();
  overset_->register_and_connect(false);
  const double t4 = mpi::wtime();
  if (insitu_) insitu_->set_mesh(overset_->mesh(), cfg_.nfield, cfg_.group, cfg_.translation, solver_->name());

  const auto t = max_times<3>(comm_, {t2 - t1, t3 - t2, t4 - t3});
  log::line_break();
  log::info(" [wake3d] REGRID/OVERSET TIMINGS (sec):");
  if (cfg_.regrid_surface) {
    log::info("          SURFACE: %f", t[0]);
    log::info("          REGRID:  %f (%d surface queries)", t[1], nquery);
  } else {
    log::info("          IGBP:    %f", t[0]);
    log::info("          REGRID:  %f", t[1]);
  }
  log::info("          OVERSET: %f", t[2]);
}

void Driver::reconnect_moving_mesh() {
  const double t1 = mpi::wtime();
  overset_->update_coordinates();
  overset_->register_and_connect(false);
  const auto t = max_times<1>(comm_, {mpi::wtime() - t1});
  log::info(" [wake3d] MESH MOTION OVERSET: %f (sec)", t[0]);
}

void Driver::time_step() {
  solver_->real2ghost();
  overset_->data_update();

  const double t1 = mpi::wtime();
  solver_->update(cfg_.time_accurate, cfg_.runtime.ncyc + ncyc_increase_);
  const double wtime = mpi::wtime() - t1;

  const double group_max = group_comm_.reduce_max_to_root(wtime);
  if (group_comm_.is_root()) {
    log::print("   Grp[%4d][%8s] SOLVER: %f", cfg_.group, solver_->name().c_str(), group_max);
  }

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
  if (!off_body_group_) solver_->update(true, 0);
}

void Driver::time_loop() {
  int index = cfg_.restart_counter;
  log::line_break();
  if (!cfg_.restart_counter) output_solution(index);
  insitu_step(index, false);
  ++index;
  log::line_break_set();

  const double ts = mpi::wtime();
  for (int i = 1; i <= cfg_.runtime.number_time_steps && i < kNever; ++i, ++index) {
    const double t1 = mpi::wtime();
    log::info(" [wake3d]   Time Step: %7d  --sec--", i);

    check_input_file();
    time_step();

    if (i % cfg_.runtime.plot_interval == 0) output_solution(index);
    insitu_step(index, i == cfg_.runtime.number_time_steps);

    if (i % cfg_.runtime.regrid_interval == 0) {
      regrid(true);  // also refreshes the coordinates and the connectivity
    } else if (cfg_.mesh_motion) {
      reconnect_moving_mesh();
    }

    const auto t = max_times<1>(comm_, {mpi::wtime() - t1});
    log::line_break();
    log::info(" Step: %d, cpu time (sec): %f", i, t[0]);
    log::line_break_set();
  }
  const auto t = max_times<1>(comm_, {mpi::wtime() - ts});
  log::info(" [wake3d] Time-stepping runtime (%d steps): %f sec (%f hrs)", cfg_.runtime.number_time_steps,
            t[0], t[0] / 3600.0);
  output_solution(index);
}

void Driver::spin_test() {
  int index = 0;
  output_solution(index);
  insitu_step(index++, false);
  for (int i = 1; i <= cfg_.runtime.number_time_steps && i < kNever; ++i, ++index) {
    log::info(" [wake3d] Time step: %d", i);
    time_step_nearbody_move();
    if (i % cfg_.runtime.plot_interval == 0) output_solution(index);
    insitu_step(index, i == cfg_.runtime.number_time_steps);
    if (i % cfg_.runtime.regrid_interval == 0) {
      regrid(true);
    } else if (cfg_.mesh_motion) {
      reconnect_moving_mesh();
    }
  }
  output_solution(index);
}

}  // namespace wake3d
