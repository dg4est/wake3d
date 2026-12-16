/**
 * \file   tioga_plugin.hpp
 * \brief  TIOGA loaded from a shared library through its tioga_*_ C interface.
 */
#pragma once

#include <mpi.h>

#include <string>
#include <vector>

#include "wake3d/shared_library.hpp"

namespace wake3d {

class TiogaPlugin {
 public:
  using SearchFn = void(double*, int*, int*, int*);
  using IntersectFn = void(int*, int*);
  using CountFacesFn = void(int*, int*);
  using GetFacesFn = void(int*, int*, double*);
  using SetFaceValuesFn = void(int*, int*, int*, int*, double*);
  using CellsWithDataFn = void(int*);
  using DonorGradientsFn = void(int*, double*, double*, int*, double*);

  TiogaPlugin() = default;
  explicit TiogaPlugin(const std::string& path);
  ~TiogaPlugin();
  TiogaPlugin(const TiogaPlugin&) = delete;
  TiogaPlugin& operator=(const TiogaPlugin&) = delete;

  /** tioga_init_ (3D) or tioga_init_dim_; throws if 2D is asked of a TIOGA without it. */
  void init(MPI_Comm comm, int dim);
  /** Frees TIOGA's state (tioga_delete_); also done on destruction. */
  void destroy() noexcept;

  void set_verbosity(int flags) const;
  /** Registers one grid: \p ntypes blocks of (vertices, count, connectivity).
   *  TIOGA keeps the array pointers until the next registration. */
  void register_grid(int body_tag, int nnode, double* xyz, int* iblank, int nwbc, int nobc, int* wbc,
                     int* obc, int ntypes, const int* nv, const int* count, int* const* conn) const;
  void set_cell_iblank(int* iblank_cell) const { setcelliblank_(iblank_cell); }
  void set_high_order_callbacks(void* corn, void* crrn, void* dit, void* cdf, void* crc) const;
  /** Face exchange of this rank's high-order grid, after
   *  set_high_order_callbacks: it receives at the flux points of its overset
   *  faces (tioga_set_face_callbacks_, optional in a TIOGA library). */
  bool has_face_exchange() const { return set_faces_ != nullptr; }
  void set_face_callbacks(CountFacesFn* count, GetFacesFn* get, SetFaceValuesFn* set, CellsWithDataFn* data) const;
  /** Gradients at the overset faces: \p donor gives those of this rank's
   *  high-order grid as a donor, \p set takes those at its faces (either may be
   *  null). Does nothing with a TIOGA that has no tioga_set_face_gradient_callbacks_. */
  void set_face_gradient_callbacks(DonorGradientsFn* donor, SetFaceValuesFn* set) const;
  /** The faces that may become overset faces, searched for at once (either may be
   *  null: none). Does nothing with a TIOGA that has no tioga_set_candidate_face_callbacks_. */
  void set_candidate_face_callbacks(CountFacesFn* count, GetFacesFn* get) const;
  /** High-order grid that receives at its receptor cells: a cell without a
   *  current solution is filled when it becomes a field cell. Does nothing with a
   *  TIOGA that has no tioga_set_cells_with_data_callback_. */
  void set_cells_with_data_callback(CellsWithDataFn* data) const;
  void set_p4est() const { set_p4est_(); }
  void set_p4est_search_callback(SearchFn* search, IntersectFn* intersect) const;
  /** TIOGA keeps the pointers (which may be null). */
  void set_resolutions(double* node_res, double* cell_res) const { setresolutions_(node_res, cell_res); }
  /** Composite bodies (abutting meshes): tioga_setcomposite_ and
   *  tioga_register_composite_body_ are optional in a TIOGA library. */
  bool has_composite_bodies() const { return setcomposite_ != nullptr && register_composite_ != nullptr; }
  void set_number_composite_bodies(int n) const;
  /** Body \p index (0-based) is the meshes with \p body_tags; a dominance flag of
   *  1 makes that mesh's cells always win as donors. */
  void register_composite_body(int index, const std::vector<int>& body_tags, const std::vector<int>& dominance,
                               double search_tol) const;
  /** The walls of mesh \p body_tag end in the ground (optional in a TIOGA library). */
  void set_buried_base(int body_tag, int direction, double depth) const;
  void preprocess_grids() const { preprocess_(); }
  void perform_connectivity() const { connect_(); }
  void perform_connectivity_high_order() const { connect_high_(); }
  void data_update(double* q, int nvar) const;
  /** data_update of \p nsamples solutions at once (tioga_dataupdate_samples_, optional).
   *  \p nlevels > 1: the samples are sets of that many time levels, the newest first, and a
   *  donor's receptor nodes give its stencils the newest level of each set
   *  (tioga_dataupdate_levels_; a TIOGA without it exchanges them as they are). */
  bool has_samples() const { return dataupdate_samples_ != nullptr; }
  bool has_levels() const { return dataupdate_levels_ != nullptr; }
  void data_update_samples(double* q, int nvar, int nsamples, int nlevels = 1) const;
  /** As data_update, for data that is not the flow solution: values for overset
   *  faces are not handed to the solver. fill: fill the same new field cells and
   *  nodes as the last data_update did (see last_fill). */
  void data_update_no_faces(double* q, int nvar, bool fill = false) const;
  /** True if the last data_update filled cells or nodes that were holes and are
   *  field ones now (on any rank); nodes: this rank's (0-based). False with a
   *  TIOGA that has no tioga_last_fill_. */
  bool last_fill(std::vector<int>& nodes) const;

  // coupling meshes (regrid_surface)
  bool has_coupling_meshes() const;
  void register_point_mesh(int id, int n, double* xyz) const;
  /** Surface of segments (2D: one block) or triangles + quadrilaterals (3D). */
  void register_surface_mesh(int id, int dim, int nnode, double* xyz, int nseg_or_tri, int* conn0,
                             int nquad, int* conn1) const;
  void define_mapping(int id, int from, int to, int method, int constraint) const;
  void compute_mappings() const { compute_mappings_(); }
  void map_data(int id, double* from, double* to, int nvar) const;

  // sliding interfaces (optional in TIOGA)
  bool has_sliding() const { return register_sliding_ != nullptr; }
  /** One side of sliding interface \p iface (1-based): \p nodes are 1-based.
   *  mode 0 abutting, 1 overlap. */
  void register_sliding_interface(int iface, int side, int master, int mode, int layers, int nnodes,
                                  int* nodes) const;
  /** Band nodes of the last connectivity and those no donor served, over all
   *  ranks; false if TIOGA cannot tell. */
  bool sliding_band_count(int& nband, int& nunserved) const;

 private:
  using InitFn = void(MPI_Comm);
  using InitDimFn = void(MPI_Comm, int*);
  using VoidFn = void();
  using IntPtrFn = void(int*);
  using RegisterGridFn = void(int*, int*, double*, int*, int*, int*, int*, int*, int*, ...);
  using HighOrderFn = void(void*, void*, void*, void*, void*);
  using SearchCbFn = void(SearchFn*, IntersectFn*);
  using SetFacesFn = void(CountFacesFn*, GetFacesFn*, SetFaceValuesFn*, CellsWithDataFn*);
  using SetFaceGradientsFn = void(DonorGradientsFn*, SetFaceValuesFn*);
  using SetCandidateFacesFn = void(CountFacesFn*, GetFacesFn*);
  using SetCellsWithDataFn = void(CellsWithDataFn*);
  using ResolutionsFn = void(double*, double*);
  using DataUpdateFn = void(double*, int*, char*);
  using SamplesUpdateFn = void(double*, int*, int*, char*);
  using LevelsUpdateFn = void(double*, int*, int*, int*, char*);
  using LastFillFn = void(int*, int*, const int**);
  using CouplingMeshFn = void(int*, int*, int*, double*, int*, ...);
  using DefineMappingFn = void(int*, int*, int*, int*, int*);
  using MapDataFn = void(int*, double*, double*, int*, char*);
  using RegisterSlidingFn = void(int*, int*, int*, int*, int*, int*, int*);
  using BandCountFn = void(int*, int*);
  using RegisterCompositeFn = void(int*, int*, int*, int*, double*);
  using SetBuriedBaseFn = void(int*, int*, double*);

  SharedLibrary lib_;
  bool initialized_ = false;
  InitFn* init_ = nullptr;
  InitDimFn* init_dim_ = nullptr;
  VoidFn* delete_ = nullptr;
  IntPtrFn* setverbose_ = nullptr;
  RegisterGridFn* registergrid_ = nullptr;
  IntPtrFn* setcelliblank_ = nullptr;
  HighOrderFn* set_highorder_ = nullptr;
  SetFacesFn* set_faces_ = nullptr;
  SetFaceGradientsFn* set_face_gradients_ = nullptr;
  SetCandidateFacesFn* set_candidate_faces_ = nullptr;
  SetCellsWithDataFn* set_cells_with_data_ = nullptr;
  LastFillFn* last_fill_ = nullptr;
  DataUpdateFn* fill_ = nullptr;  // tioga_dataupdate_fill_
  VoidFn* set_p4est_ = nullptr;
  SearchCbFn* set_search_cb_ = nullptr;
  ResolutionsFn* setresolutions_ = nullptr;
  VoidFn* preprocess_ = nullptr;
  VoidFn* connect_ = nullptr;
  VoidFn* connect_high_ = nullptr;
  DataUpdateFn* dataupdate_ = nullptr;
  SamplesUpdateFn* dataupdate_samples_ = nullptr;
  LevelsUpdateFn* dataupdate_levels_ = nullptr;
  CouplingMeshFn* coupling_mesh_ = nullptr;
  DefineMappingFn* define_mapping_ = nullptr;
  VoidFn* compute_mappings_ = nullptr;
  MapDataFn* map_data_ = nullptr;
  RegisterSlidingFn* register_sliding_ = nullptr;
  BandCountFn* band_count_ = nullptr;
  IntPtrFn* setcomposite_ = nullptr;
  RegisterCompositeFn* register_composite_ = nullptr;
  SetBuriedBaseFn* set_buried_base_ = nullptr;
};

}  // namespace wake3d
