#include "wake3d/tioga_plugin.hpp"

#include "wake3d/log.hpp"

namespace wake3d {
namespace {
char kRow[] = "row";

// TIOGA's callbacks carry no context: the solver's, and whether it wants values
TiogaPlugin::SetFaceValuesFn* solver_set_faces = nullptr;
TiogaPlugin::SetFaceValuesFn* solver_set_gradients = nullptr;
bool deliver_faces = true;
void set_face_values(int* nfaces, int* served, int* npoints, int* nvar, double* values) {
  if (deliver_faces) solver_set_faces(nfaces, served, npoints, nvar, values);
}
void set_face_gradients(int* nfaces, int* served, int* npoints, int* nvar, double* gradients) {
  if (deliver_faces) solver_set_gradients(nfaces, served, npoints, nvar, gradients);
}
}  // namespace

TiogaPlugin::TiogaPlugin(const std::string& path) : lib_(path) {
  init_ = lib_.required<InitFn>("tioga_init_");
  init_dim_ = lib_.optional<InitDimFn>("tioga_init_dim_");
  delete_ = lib_.optional<VoidFn>("tioga_delete_");
  setverbose_ = lib_.required<IntPtrFn>("tioga_setverbosity_");
  registergrid_ = lib_.required<RegisterGridFn>("tioga_registergrid_data_");
  setcelliblank_ = lib_.required<IntPtrFn>("tioga_setcelliblank_");
  set_highorder_ = lib_.required<HighOrderFn>("tioga_set_highorder_callback_");
  set_faces_ = lib_.optional<SetFacesFn>("tioga_set_face_callbacks_");
  set_cells_with_data_ = lib_.optional<SetCellsWithDataFn>("tioga_set_cells_with_data_callback_");
  last_fill_ = lib_.optional<LastFillFn>("tioga_last_fill_");
  fill_ = lib_.optional<DataUpdateFn>("tioga_dataupdate_fill_");
  set_face_gradients_ = lib_.optional<SetFaceGradientsFn>("tioga_set_face_gradient_callbacks_");
  set_candidate_faces_ = lib_.optional<SetCandidateFacesFn>("tioga_set_candidate_face_callbacks_");
  set_p4est_ = lib_.required<VoidFn>("tioga_set_p4est_");
  set_search_cb_ = lib_.required<SearchCbFn>("tioga_set_p4est_search_callback_");
  setresolutions_ = lib_.required<ResolutionsFn>("tioga_setresolutions_");
  preprocess_ = lib_.required<VoidFn>("tioga_preprocess_grids_");
  connect_ = lib_.required<VoidFn>("tioga_performconnectivity_");
  connect_high_ = lib_.required<VoidFn>("tioga_performconnectivity_highorder_");
  dataupdate_ = lib_.required<DataUpdateFn>("tioga_dataupdate_");
  dataupdate_samples_ = lib_.optional<SamplesUpdateFn>("tioga_dataupdate_samples_");
  dataupdate_levels_ = lib_.optional<LevelsUpdateFn>("tioga_dataupdate_levels_");

  coupling_mesh_ = lib_.optional<CouplingMeshFn>("tioga_register_coupling_mesh_");
  define_mapping_ = lib_.optional<DefineMappingFn>("tioga_define_mapping_");
  compute_mappings_ = lib_.optional<VoidFn>("tioga_compute_mappings_");
  map_data_ = lib_.optional<MapDataFn>("tioga_map_data_");

  register_sliding_ = lib_.optional<RegisterSlidingFn>("tioga_register_sliding_interface_");
  band_count_ = lib_.optional<BandCountFn>("tioga_getslidingbandcount_");
  setcomposite_ = lib_.optional<IntPtrFn>("tioga_setcomposite_");
  register_composite_ = lib_.optional<RegisterCompositeFn>("tioga_register_composite_body_");
  set_buried_base_ = lib_.optional<SetBuriedBaseFn>("tioga_set_buried_base_");
}

TiogaPlugin::~TiogaPlugin() { destroy(); }

void TiogaPlugin::init(MPI_Comm comm, int dim) {
  if (dim == 3) {
    init_(comm);
  } else {
    if (!init_dim_) throw Error("dimension 2 needs a TIOGA with tioga_init_dim_", true);
    init_dim_(comm, &dim);
  }
  initialized_ = true;
}

void TiogaPlugin::destroy() noexcept {
  if (initialized_ && delete_) delete_();
  initialized_ = false;
}

void TiogaPlugin::set_verbosity(int flags) const { setverbose_(&flags); }

void TiogaPlugin::register_sliding_interface(int iface, int side, int master, int mode, int layers, int nnodes,
                                             int* nodes) const {
  if (!register_sliding_) throw Error("sliding interfaces need a TIOGA with tioga_register_sliding_interface_", true);
  register_sliding_(&iface, &side, &master, &mode, &layers, &nnodes, nodes);
}

bool TiogaPlugin::sliding_band_count(int& nband, int& nunserved) const {
  nband = nunserved = 0;
  if (!band_count_) return false;
  band_count_(&nband, &nunserved);
  return true;
}

void TiogaPlugin::register_grid(int body_tag, int nnode, double* xyz, int* iblank, int nwbc, int nobc,
                                int* wbc, int* obc, int ntypes, const int* nv, const int* count,
                                int* const* conn) const {
  // TIOGA reads the counts at registration and keeps only the array pointers
  int nvv[4], cnt[4];
  for (int i = 0; i < ntypes; ++i) {
    nvv[i] = nv[i];
    cnt[i] = count[i];
  }
  if (ntypes == 2) {
    registergrid_(&body_tag, &nnode, xyz, iblank, &nwbc, &nobc, wbc, obc, &ntypes, &nvv[0], &cnt[0],
                  conn[0], &nvv[1], &cnt[1], conn[1]);
  } else if (ntypes == 4) {
    registergrid_(&body_tag, &nnode, xyz, iblank, &nwbc, &nobc, wbc, obc, &ntypes, &nvv[0], &cnt[0],
                  conn[0], &nvv[1], &cnt[1], conn[1], &nvv[2], &cnt[2], conn[2], &nvv[3], &cnt[3],
                  conn[3]);
  } else {
    throw Error(log::format("register_grid: %d cell blocks (2 or 4 expected)", ntypes));
  }
}

void TiogaPlugin::set_high_order_callbacks(void* corn, void* crrn, void* dit, void* cdf, void* crc) const {
  set_highorder_(corn, crrn, dit, cdf, crc);
}

void TiogaPlugin::set_face_callbacks(CountFacesFn* count, GetFacesFn* get, SetFaceValuesFn* set,
                                     CellsWithDataFn* data) const {
  if (!set_faces_) throw Error("overset_exchange: face needs a TIOGA with tioga_set_face_callbacks_", true);
  solver_set_faces = set;
  set_faces_(count, get, &set_face_values, data);
}

void TiogaPlugin::set_face_gradient_callbacks(DonorGradientsFn* donor, SetFaceValuesFn* set) const {
  if (!set_face_gradients_) return;
  solver_set_gradients = set;
  set_face_gradients_(donor, set ? &set_face_gradients : nullptr);
}

void TiogaPlugin::set_candidate_face_callbacks(CountFacesFn* count, GetFacesFn* get) const {
  if (set_candidate_faces_) set_candidate_faces_(count, get);
}

void TiogaPlugin::set_cells_with_data_callback(CellsWithDataFn* data) const {
  if (set_cells_with_data_) set_cells_with_data_(data);
}

void TiogaPlugin::set_p4est_search_callback(SearchFn* search, IntersectFn* intersect) const {
  set_search_cb_(search, intersect);
}

void TiogaPlugin::set_number_composite_bodies(int n) const {
  if (!has_composite_bodies()) throw Error("composite bodies need a TIOGA with tioga_register_composite_body_", true);
  setcomposite_(&n);
}

void TiogaPlugin::register_composite_body(int index, const std::vector<int>& body_tags,
                                          const std::vector<int>& dominance, double search_tol) const {
  if (!has_composite_bodies()) throw Error("composite bodies need a TIOGA with tioga_register_composite_body_", true);
  if (dominance.size() != body_tags.size()) throw Error("register_composite_body: one dominance flag per body tag");
  // TIOGA copies the arrays
  std::vector<int> tags(body_tags), dom(dominance);
  int count = static_cast<int>(tags.size());
  register_composite_(&index, tags.data(), dom.data(), &count, &search_tol);
}

void TiogaPlugin::set_buried_base(int body_tag, int direction, double depth) const {
  if (!set_buried_base_) throw Error("buried_base needs a TIOGA with tioga_set_buried_base_", true);
  set_buried_base_(&body_tag, &direction, &depth);
}

void TiogaPlugin::data_update(double* q, int nvar) const { dataupdate_(q, &nvar, kRow); }

void TiogaPlugin::data_update_samples(double* q, int nvar, int nsamples, int nlevels) const {
  if (!dataupdate_samples_) throw Error("overset_coupling needs a TIOGA with tioga_dataupdate_samples_", true);
  if (nlevels > 1 && dataupdate_levels_) {
    dataupdate_levels_(q, &nvar, &nsamples, &nlevels, kRow);
    return;
  }
  dataupdate_samples_(q, &nvar, &nsamples, kRow);
}

bool TiogaPlugin::last_fill(std::vector<int>& nodes) const {
  nodes.clear();
  if (!last_fill_ || !fill_) return false;
  int global = 0, count = 0;
  const int* list = nullptr;
  last_fill_(&global, &count, &list);
  nodes.assign(list, list + count);
  return global > 0;
}

void TiogaPlugin::data_update_no_faces(double* q, int nvar, bool fill) const {
  deliver_faces = false;
  (fill ? fill_ : dataupdate_)(q, &nvar, kRow);
  deliver_faces = true;
}

bool TiogaPlugin::has_coupling_meshes() const {
  return coupling_mesh_ && define_mapping_ && compute_mappings_ && map_data_;
}

void TiogaPlugin::register_point_mesh(int id, int n, double* xyz) const {
  int cell_dim = 0, ntypes = 0;
  coupling_mesh_(&id, &cell_dim, &n, xyz, &ntypes);
}

void TiogaPlugin::register_surface_mesh(int id, int dim, int nnode, double* xyz, int nseg_or_tri,
                                        int* conn0, int nquad, int* conn1) const {
  int cell_dim = dim - 1;
  if (dim == 2) {
    int ntypes = 1, nv = 2;
    coupling_mesh_(&id, &cell_dim, &nnode, xyz, &ntypes, &nv, &nseg_or_tri, conn0);
  } else {
    int ntypes = 2, nv3 = 3, nv4 = 4;
    coupling_mesh_(&id, &cell_dim, &nnode, xyz, &ntypes, &nv3, &nseg_or_tri, conn0, &nv4, &nquad, conn1);
  }
}

void TiogaPlugin::define_mapping(int id, int from, int to, int method, int constraint) const {
  define_mapping_(&id, &from, &to, &method, &constraint);
}

void TiogaPlugin::map_data(int id, double* from, double* to, int nvar) const {
  map_data_(&id, from, to, &nvar, kRow);
}

}  // namespace wake3d
