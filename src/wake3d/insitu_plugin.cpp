#include "wake3d/insitu_plugin.hpp"

#include "wake3d/log.hpp"

namespace wake3d {

InsituPlugin::InsituPlugin(const std::string& library, const mpi::Comm& comm, const std::filesystem::path& input)
    : lib_(library) {
  const auto version = lib_.required<int()>("wake3d_insitu_abi_version")();
  if (version != WAKE3D_INSITU_ABI_VERSION) {
    throw Error(log::format("%s: in-situ interface version %d, the driver needs %d", library.c_str(), version,
                            WAKE3D_INSITU_ABI_VERSION),
                true);
  }
  initialize_ = lib_.required<int(int, const char*)>("wake3d_insitu_initialize");
  set_mesh_ = lib_.required<int(const wake3d_insitu_mesh*)>("wake3d_insitu_set_mesh");
  execute_ = lib_.required<int(int, int)>("wake3d_insitu_execute");
  finalize_ = lib_.required<void()>("wake3d_insitu_finalize");

  const int err = initialize_(static_cast<int>(MPI_Comm_c2f(comm.get())), input.c_str());
  open_ = comm.all(err == 0);
  if (!open_) {
    log::warn("in-situ visualization could not start: it is off for this run");
    finalize_();
  }
}

InsituPlugin::~InsituPlugin() { finalize(); }

void InsituPlugin::set_mesh(const MeshView& m, int nfield, int group, const std::array<double, 3>& translation,
                            const std::string& solver_name) {
  if (!open_) return;
  solver_name_ = solver_name;
  wake3d_insitu_mesh v{};
  v.dim = m.dim;
  v.nfield = nfield;
  v.group = group;
  v.body_tag = m.body_tag;
  v.solver_name = solver_name_.c_str();
  v.nnode = m.nnode;
  v.xyz = m.xgeom;
  for (int d = 0; d < 3; ++d) v.translation[d] = translation[d];
  v.soln = m.soln;
  v.iblank = m.iblank;
  v.iblank_cell = m.iblank_cell;
  for (int t = 0; t < kNumCellTypes; ++t) {
    v.ncell[t] = m.blocks[t].count;
    v.conn[t] = m.blocks[t].conn;
  }
  if (m.is_high_order()) {
    v.create_donor_frac = m.high_order.create_donor_frac;
    v.donor_inclusion_test =
        reinterpret_cast<void (*)(int*, double*, int*, double*)>(m.high_order.donor_inclusion_test);
  }
  if (set_mesh_(&v) != 0) log::rank_warn("in-situ: set_mesh failed");
}

void InsituPlugin::execute(int step, bool final_step) {
  if (open_ && execute_(step, final_step ? 1 : 0) != 0) log::rank_warn("in-situ: step %d failed", step);
}

void InsituPlugin::finalize() noexcept {
  if (!open_) return;
  open_ = false;
  finalize_();
}

}  // namespace wake3d
