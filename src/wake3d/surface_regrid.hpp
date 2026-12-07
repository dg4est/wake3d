/**
 * \file   surface_regrid.hpp
 * \brief  Off-body regridding driven by the near-body outer boundary surfaces
 *         (regrid_surface: 1).
 *
 * Every near-body rank extracts the faces of its partition whose nodes are
 * all outer boundary nodes (segments in 2D), with a spacing h per node (the
 * mean length of its face edges), and registers them with TIOGA as coupling
 * mesh 1. During its regrid the off-body solver asks, once per refinement
 * pass, for the distance from its cell centers (coupling mesh 2) to that
 * surface and the spacing there: a TIOGA nearest-projection mapping of the
 * surface coordinates and h onto the centers. The mapping is collective over
 * all ranks, so the near-body ranks answer each query until the off-body ranks
 * report that they are done.
 */
#pragma once

#include <array>
#include <span>
#include <vector>

#include "wake3d/mesh.hpp"
#include "wake3d/mpi.hpp"

namespace wake3d {

class SolverPlugin;
class TiogaPlugin;

/** One rank's outer boundary surface, renumbered to its own nodes. */
struct BoundarySurface {
  int nnode = 0;
  std::vector<double> xyz;  ///< dim per node
  std::vector<double> h;    ///< spacing per node
  /** 2D: [0] segments; 3D: [0] triangles, [1] quadrilaterals. 1-based. */
  std::array<std::vector<int>, 2> faces;
  int face_count(int t, int dim) const;
};

/** The faces of \p mesh whose nodes are all in \p on_boundary (one flag per
 *  node), with node spacings from \p xyz (dim per node). */
BoundarySurface extract_boundary_surface(const MeshView& mesh, std::span<const double> xyz,
                                         std::span<const unsigned char> on_boundary);

class SurfaceRegrid {
 public:
  SurfaceRegrid(const mpi::Comm& comm, const TiogaPlugin& tioga, const SolverPlugin& solver, int dim,
                bool off_body);
  ~SurfaceRegrid();
  SurfaceRegrid(const SurfaceRegrid&) = delete;
  SurfaceRegrid& operator=(const SurfaceRegrid&) = delete;

  /** Throws (collectively) unless TIOGA has coupling meshes and the off-body
   *  solver has driver_interface_surface_regrid. */
  void check() const;

  /** Builds this rank's surface and registers it with TIOGA. Collective. */
  void prepare(const MeshView& mesh, std::span<const double> xyz);
  /** Lets the off-body solver regrid while the other ranks answer its surface
   *  queries. Returns the number of queries. Collective. */
  int run();

 private:
  static void query_callback(int* n, double* x, double* dist, double* h);
  void query_points(int n, double* x, double* dist, double* h);
  bool query_round(bool active) const;

  const mpi::Comm& comm_;
  const TiogaPlugin& tioga_;
  const SolverPlugin& solver_;
  int dim_;
  bool off_body_;
  bool mapping_defined_ = false;
  BoundarySurface surface_;
  std::vector<double> values_;  ///< mapped per surface node: coordinates and h (dim+1)

  static SurfaceRegrid* active_;
};

}  // namespace wake3d
