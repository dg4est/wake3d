#include "wake3d/solver_plugin.hpp"

#include <algorithm>

#include "wake3d/log.hpp"

namespace wake3d {

SolverPlugin::SolverPlugin(const std::string& path) : lib_(path) {
  init_mpi_ = lib_.required<InitGroupMpiFn>("driver_interface_initialize_group_mpi");
  initialize_ = lib_.required<VoidFn>("driver_interface_initialize");
  steady_ = lib_.required<UpdateFn>("driver_interface_steady_update");
  unsteady_ = lib_.required<UpdateFn>("driver_interface_unsteady_update");
  output_ = lib_.required<OutputFn>("driver_interface_output_solution");

  // mesh: get_mesh/get_cells/get_pointers (any dimension) if the solver has
  // all three, otherwise get_data/set_pointers (3D)
  get_mesh_ = lib_.optional<GetMeshFn>("driver_interface_get_mesh");
  get_cells_ = lib_.optional<GetCellsFn>("driver_interface_get_cells");
  get_pointers_ = lib_.optional<GetPointersFn>("driver_interface_get_pointers");
  if (!get_mesh_ || !get_cells_ || !get_pointers_) {
    get_mesh_ = nullptr;
    get_cells_ = nullptr;
    get_pointers_ = nullptr;
    get_data_ = lib_.required<GetDataFn>("driver_interface_get_data");
    set_pointers_ = lib_.required<SetPointersFn>("driver_interface_set_pointers");
  }

  real2ghost_ = lib_.optional<VoidFn>("driver_interface_real2ghost");
  iblank_corrector_ = lib_.optional<VoidFn>("driver_interface_iblank_corrector");
  // (the name before: solver builds that still export it)
  if (!iblank_corrector_) iblank_corrector_ = lib_.optional<VoidFn>("driver_interface_iblank_flipper");
  get_igbp_ = lib_.optional<GetIgbpFn>("driver_interface_get_igbp_data");
  igbp_regrid_ = lib_.optional<IgbpRegridFn>("driver_interface_igbp_regrid");
  surface_regrid_ = lib_.optional<SurfaceRegridFn>("driver_interface_surface_regrid");
  point_inclusion_ = lib_.optional<PointInclusionFn>("driver_interface_point_inclusion");
  bbox_ = lib_.optional<BoundingBoxFn>("driver_interface_bounding_box_intersection");
  basis_ = lib_.optional<BasisFn>("driver_interface_basis_and_derivative");
  shutdown_ = lib_.optional<VoidFn>("driver_interface_shutdown");

  set_restart_replicate_ = lib_.optional<SetFlagFn>("driver_interface_set_restart_replicate");

  face_callbacks_ = lib_.optional<FaceCallbacksFn>("driver_interface_get_face_callbacks");
  candidate_face_callbacks_ =
      lib_.optional<CandidateFaceCallbacksFn>("driver_interface_get_candidate_face_callbacks");
  face_gradient_callbacks_ =
      lib_.optional<FaceGradientCallbacksFn>("driver_interface_get_face_gradient_callbacks");
  cells_with_data_ = lib_.optional<CellsWithDataCallbackFn>("driver_interface_get_cells_with_data_callback");
  turb_data_ = lib_.optional<TurbDataFn>("driver_interface_get_turb_data");
  set_samples_ = lib_.optional<SetSamplesFn>("driver_interface_set_time_samples");
  get_samples_ = lib_.optional<SetFlagFn>("driver_interface_get_time_samples");
  send_samples_ = lib_.optional<SendSamplesFn>("driver_interface_send_samples");
  receive_samples_ = lib_.optional<ReceiveSamplesFn>("driver_interface_receive_samples");
  repeat_window_ = lib_.optional<VoidFn>("driver_interface_repeat_window");

  // sliding boundaries: both functions or neither
  sliding_count_ = lib_.optional<SlidingCountFn>("driver_interface_get_sliding_count");
  sliding_nodes_ = lib_.optional<SlidingNodesFn>("driver_interface_get_sliding_nodes");
  if (!sliding_count_ != !sliding_nodes_) {
    log::warn("solver %s has only one of driver_interface_get_sliding_count/_nodes: no sliding boundaries",
              name().c_str());
    sliding_count_ = nullptr;
    sliding_nodes_ = nullptr;
  }
}

void SolverPlugin::initialize_group_mpi(MPI_Comm group_comm) const {
  MPI_Fint f = MPI_Comm_c2f(group_comm);
  init_mpi_(&f);
}

bool SolverPlugin::set_restart_replicate(bool on) const {
  if (!set_restart_replicate_) return false;
  int flag = on ? 1 : 0;
  set_restart_replicate_(&flag);
  return true;
}

bool SolverPlugin::face_callbacks(CountFacesFn*& count, GetFacesFn*& get, SetFaceValuesFn*& set,
                                  CellsWithDataFn*& data) const {
  count = nullptr;
  get = nullptr;
  set = nullptr;
  data = nullptr;
  if (face_callbacks_) face_callbacks_(&count, &get, &set, &data);
  return count && get && set && data;
}

void SolverPlugin::face_gradient_callbacks(DonorGradientsFn*& donor, SetFaceValuesFn*& set) const {
  donor = nullptr;
  set = nullptr;
  if (face_gradient_callbacks_) face_gradient_callbacks_(&donor, &set);
}

void SolverPlugin::candidate_face_callbacks(CountFacesFn*& count, GetFacesFn*& get) const {
  count = nullptr;
  get = nullptr;
  if (candidate_face_callbacks_) candidate_face_callbacks_(&count, &get);
}

SolverPlugin::CellsWithDataFn* SolverPlugin::cells_with_data() const {
  CellsWithDataFn* data = nullptr;
  if (cells_with_data_) cells_with_data_(&data);
  return data;
}

void SolverPlugin::set_time_samples(int nsamples, bool repeat) const {
  int flag = repeat ? 1 : 0;
  set_samples_(&nsamples, &flag);
}

int SolverPlugin::restored_time_samples() const {
  int n = 0;
  if (get_samples_) get_samples_(&n);
  return n;
}

double* SolverPlugin::send_samples(bool end, int nvar, int nsamples) const {
  int flag = end ? 1 : 0;
  double* q = nullptr;
  send_samples_(&flag, &nvar, &nsamples, &q);
  return q;
}

void SolverPlugin::receive_samples(bool end, int nvar, int nsamples, int nvalid) const {
  int flag = end ? 1 : 0;
  receive_samples_(&flag, &nvar, &nsamples, &nvalid);
}

TurbulenceView SolverPlugin::turbulence() const {
  TurbulenceView t;
  if (turb_data_) turb_data_(&t.nvar, &t.stride, &t.model, &t.values);
  if (!t.values || t.nvar < 1) t = TurbulenceView{};
  return t;
}

void SolverPlugin::update(bool time_accurate, int ncyc) const {
  (time_accurate ? unsteady_ : steady_)(&ncyc);
}

int SolverPlugin::dimension() const {
  if (!get_mesh_) return 3;
  int tag = 0, dim = 0, nnode = 0, nwbc = 0, nobc = 0, ntypes = 0;
  get_mesh_(&tag, &dim, &nnode, &nwbc, &nobc, &ntypes);
  return dim;
}

MeshView SolverPlugin::mesh(int dim) const {
  MeshView m = get_mesh_ ? mesh_by_blocks(dim) : mesh_legacy();
  add_sliding(m);
  return m;
}

void SolverPlugin::add_sliding(MeshView& m) const {
  if (!sliding_count_) return;
  int nsets = 0;
  sliding_count_(&nsets);
  for (int k = 1; k <= nsets; ++k) {
    SlidingSet s;
    int set = k;
    sliding_nodes_(&set, &s.id, &s.nnodes, &s.nodes);
    if (s.nnodes < 0 || (s.nnodes > 0 && !s.nodes)) {
      throw Error(log::format("solver %s sliding boundary %d (id %d): %d nodes at %p", name().c_str(), k, s.id,
                              s.nnodes, static_cast<void*>(s.nodes)));
    }
    m.sliding.push_back(s);
  }
}

MeshView SolverPlugin::mesh_legacy() const {
  MeshView m;
  m.dim = 3;
  HighOrderCallbacks& ho = m.high_order;
  set_pointers_(&m.soln, &m.xgeom, &m.iblank, &m.iwbcnode, &m.iobcnode, &m.block(CellType::Tet).conn,
                &m.block(CellType::Pyramid).conn, &m.block(CellType::Prism).conn,
                &m.block(CellType::Hex).conn, &m.iblank_cell, &ho.count_receptor_nodes,
                &ho.create_receptor_nodes, &ho.donor_inclusion_test, &ho.create_donor_frac,
                &ho.convert_to_receptor_coefficients);
  get_data_(&m.body_tag, &m.nnode, &m.nwbc, &m.nobc, &m.block(CellType::Tet).count,
            &m.block(CellType::Pyramid).count, &m.block(CellType::Prism).count,
            &m.block(CellType::Hex).count);
  return m;
}

MeshView SolverPlugin::mesh_by_blocks(int dim) const {
  MeshView m;
  HighOrderCallbacks& ho = m.high_order;
  get_pointers_(&m.soln, &m.xgeom, &m.iblank, &m.iwbcnode, &m.iobcnode, &m.iblank_cell,
                &ho.count_receptor_nodes, &ho.create_receptor_nodes, &ho.donor_inclusion_test,
                &ho.create_donor_frac, &ho.convert_to_receptor_coefficients);
  int ntypes = 0;
  get_mesh_(&m.body_tag, &m.dim, &m.nnode, &m.nwbc, &m.nobc, &ntypes);

  bool seen[kNumCellTypes] = {};
  for (int k = 1; k <= ntypes; ++k) {
    int nv = 0, ncell = 0;
    int* conn = nullptr;
    get_cells_(&k, &nv, &ncell, &conn);
    const auto type = cell_type_from_vertices(dim, nv);
    if (!type || seen[static_cast<int>(*type)]) {
      throw Error(log::format("solver %s cell block %d: %d vertices per cell is not a %dD cell type, "
                              "or a second block of that type",
                              name().c_str(), k, nv, dim));
    }
    seen[static_cast<int>(*type)] = true;
    m.block(*type) = CellBlock{ncell, conn};
  }
  return m;
}

void SolverPlugin::get_igbp_data(int& n, int*& index, double*& dx) const {
  if (get_igbp_) get_igbp_(&n, &index, &dx);
}

void SolverPlugin::igbp_regrid(int n, double* x, double* y, double* z, double* dx) const {
  if (igbp_regrid_) igbp_regrid_(n, x, y, z, dx);
}

void SolverPlugin::point_inclusion(int npoint, double* x, int* cell_id) const {
  if (point_inclusion_) {
    point_inclusion_(&npoint, x, cell_id);
  } else {
    std::fill(cell_id, cell_id + npoint, -1);
  }
}

void SolverPlugin::bounding_box_intersection(int nbox, double* lo, double* hi, int* flags) const {
  if (bbox_) {
    bbox_(&nbox, lo, hi, flags);
  } else {
    std::fill(flags, flags + nbox, 0);
  }
}

}  // namespace wake3d
