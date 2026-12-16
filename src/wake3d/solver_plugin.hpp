/**
 * \file   solver_plugin.hpp
 * \brief  A flow solver loaded from a shared library through the
 *         driver_interface_* functions (the interface is unchanged from the
 *         original C driver; see README.md).
 */
#pragma once

#include <mpi.h>

#include <string>

#include "wake3d/mesh.hpp"
#include "wake3d/shared_library.hpp"
#include "wake3d/turbulence.hpp"

namespace wake3d {

class SolverPlugin {
 public:
  // driver_interface_* signatures
  using InitGroupMpiFn = void(MPI_Fint*);
  using VoidFn = void();
  using UpdateFn = void(int*);
  using SetPointersFn = void(double**, double**, int**, int**, int**, int**, int**, int**, int**, int**,
                             void**, void**, void**, CreateDonorFracFn**, void**);
  using GetDataFn = void(int*, int*, int*, int*, int*, int*, int*, int*);
  using GetMeshFn = void(int*, int*, int*, int*, int*, int*);
  using GetCellsFn = void(int*, int*, int*, int**);
  using GetPointersFn = void(double**, double**, int**, int**, int**, int**, void**, void**, void**,
                             CreateDonorFracFn**, void**);
  using OutputFn = void(int*);
  using GetIgbpFn = void(int*, int**, double**);
  using IgbpRegridFn = void(int, double*, double*, double*, double*);
  using SurfaceQueryFn = void(int*, double*, double*, double*);
  using SurfaceRegridFn = void(SurfaceQueryFn*);
  using PointInclusionFn = void(int*, double*, int*);
  using BoundingBoxFn = void(int*, double*, double*, int*);
  using BasisFn = void(int*, int*, double*, double*, double*);
  using SlidingCountFn = void(int*);
  using SlidingNodesFn = void(int*, int*, int*, int**);
  using SetFlagFn = void(int*);
  using CountFacesFn = void(int*, int*);
  using GetFacesFn = void(int*, int*, double*);
  using SetFaceValuesFn = void(int*, int*, int*, int*, double*);
  using CellsWithDataFn = void(int*);
  using FaceCallbacksFn = void(CountFacesFn**, GetFacesFn**, SetFaceValuesFn**, CellsWithDataFn**);
  using DonorGradientsFn = void(int*, double*, double*, int*, double*);
  using FaceGradientCallbacksFn = void(DonorGradientsFn**, SetFaceValuesFn**);
  using CandidateFaceCallbacksFn = void(CountFacesFn**, GetFacesFn**);
  using CellsWithDataCallbackFn = void(CellsWithDataFn**);
  using SetSamplesFn = void(int*, int*);
  using SendSamplesFn = void(int*, int*, int*, double**);
  using ReceiveSamplesFn = void(int*, int*, int*, int*);
  using TurbDataFn = void(int*, int*, int*, double**);

  SolverPlugin() = default;
  /** Loads the library and its functions; throws if a required one is missing. */
  explicit SolverPlugin(const std::string& path);

  const std::string& name() const { return lib_.short_name(); }

  // ---- required ----
  void initialize_group_mpi(MPI_Comm group_comm) const;
  void initialize() const { initialize_(); }
  void update(bool time_accurate, int ncyc) const;
  void output_solution(int index) const { output_(&index); }

  /** The solver's space dimension: from driver_interface_get_mesh, or 3 for a
   *  solver with only the older get_data/set_pointers interface. */
  int dimension() const;
  bool has_mesh_interface() const { return get_mesh_ != nullptr; }

  /** Asks the solver for its mesh and solution pointers, and its sliding
   *  boundaries if it has driver_interface_get_sliding_count/_nodes. Throws on
   *  a cell block whose vertex count is not a cell type of \p dim. */
  MeshView mesh(int dim) const;

  // ---- optional (no-ops when the solver lacks them) ----
  /** driver_interface_set_restart_replicate, before initialize(): whether a
   *  restart applies the replicate transform to the restarted coordinates.
   *  False if the solver has no such function. */
  bool set_restart_replicate(bool on) const;
  void real2ghost() const { if (real2ghost_) real2ghost_(); }
  void iblank_corrector() const { if (iblank_corrector_) iblank_corrector_(); }
  void get_igbp_data(int& n, int*& index, double*& dx) const;
  void igbp_regrid(int n, double* x, double* y, double* z, double* dx) const;
  bool has_surface_regrid() const { return surface_regrid_ != nullptr; }
  void surface_regrid(SurfaceQueryFn* query) const { if (surface_regrid_) surface_regrid_(query); }
  /** Cell ids of the points in this rank's part of the mesh (-1: not here). */
  void point_inclusion(int npoint, double* x, int* cell_id) const;
  bool has_bounding_box_intersection() const { return bbox_ != nullptr; }
  /** 1 for each box that intersects this rank's part of the mesh. */
  void bounding_box_intersection(int nbox, double* lo, double* hi, int* flags) const;
  /** driver_interface_get_face_callbacks: switches a high-order solver to
   *  receiving at its overset faces (TIOGA's face callbacks). False if it has
   *  no such function or its settings do not allow it. */
  bool face_callbacks(CountFacesFn*& count, GetFacesFn*& get, SetFaceValuesFn*& set, CellsWithDataFn*& data) const;
  /** driver_interface_get_face_gradient_callbacks: the solver's donor gradients
   *  and where it takes those at its overset faces; null if it lacks either. */
  void face_gradient_callbacks(DonorGradientsFn*& donor, SetFaceValuesFn*& set) const;
  /** driver_interface_get_candidate_face_callbacks: the faces that may become
   *  overset faces; null if the solver does not list them. */
  void candidate_face_callbacks(CountFacesFn*& count, GetFacesFn*& get) const;
  /** driver_interface_get_cells_with_data_callback: which cells have a current
   *  solution, for the exchange at receptor cells; null if the solver lacks it. */
  CellsWithDataFn* cells_with_data() const;
  /** Coupling in time (README, "Coupling in time"): whether the solver has all of
   *  driver_interface_set_time_samples, _send_samples, _receive_samples and _repeat_window. */
  bool has_time_samples() const { return set_samples_ && send_samples_ && receive_samples_ && repeat_window_; }
  void set_time_samples(int nsamples, bool repeat) const;
  /** Solutions at the starts of earlier windows that the solver has from its restart files
   *  (driver_interface_get_time_samples, optional: 0 without it). Collective in the group. */
  int restored_time_samples() const;
  /** The data to exchange: the solution at the last window starts, or (\p end) that at the
   *  end of this window, one sample; three rows of \p nvar values for each (README). */
  double* send_samples(bool end, int nvar, int nsamples) const;
  /** They were exchanged; \p nvalid samples are solutions of different times. */
  void receive_samples(bool end, int nvar, int nsamples, int nvalid) const;
  /** Back to the start of the window, which the next update repeats. */
  void repeat_window() const { repeat_window_(); }
  /** driver_interface_get_turb_data: no variables if the solver lacks it. */
  TurbulenceView turbulence() const;
  BasisFn* basis_and_derivative() const { return basis_; }
  /** driver_interface_shutdown, if the solver has it. */
  void shutdown() const { if (shutdown_) shutdown_(); }

 private:
  MeshView mesh_legacy() const;
  MeshView mesh_by_blocks(int dim) const;
  void add_sliding(MeshView& m) const;

  SharedLibrary lib_;
  InitGroupMpiFn* init_mpi_ = nullptr;
  VoidFn* initialize_ = nullptr;
  UpdateFn* steady_ = nullptr;
  UpdateFn* unsteady_ = nullptr;
  OutputFn* output_ = nullptr;
  SetPointersFn* set_pointers_ = nullptr;
  GetDataFn* get_data_ = nullptr;
  GetMeshFn* get_mesh_ = nullptr;
  GetCellsFn* get_cells_ = nullptr;
  GetPointersFn* get_pointers_ = nullptr;

  VoidFn* real2ghost_ = nullptr;
  VoidFn* iblank_corrector_ = nullptr;
  GetIgbpFn* get_igbp_ = nullptr;
  IgbpRegridFn* igbp_regrid_ = nullptr;
  SurfaceRegridFn* surface_regrid_ = nullptr;
  PointInclusionFn* point_inclusion_ = nullptr;
  BoundingBoxFn* bbox_ = nullptr;
  SlidingCountFn* sliding_count_ = nullptr;
  SlidingNodesFn* sliding_nodes_ = nullptr;
  SetFlagFn* set_restart_replicate_ = nullptr;
  FaceCallbacksFn* face_callbacks_ = nullptr;
  FaceGradientCallbacksFn* face_gradient_callbacks_ = nullptr;
  CandidateFaceCallbacksFn* candidate_face_callbacks_ = nullptr;
  CellsWithDataCallbackFn* cells_with_data_ = nullptr;
  TurbDataFn* turb_data_ = nullptr;
  SetSamplesFn* set_samples_ = nullptr;
  SetFlagFn* get_samples_ = nullptr;
  SendSamplesFn* send_samples_ = nullptr;
  ReceiveSamplesFn* receive_samples_ = nullptr;
  VoidFn* repeat_window_ = nullptr;
  BasisFn* basis_ = nullptr;
  VoidFn* shutdown_ = nullptr;
};

}  // namespace wake3d
