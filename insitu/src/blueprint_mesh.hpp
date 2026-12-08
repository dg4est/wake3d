/**
 * \file   blueprint_mesh.hpp
 * \brief  A rank's wake3d mesh as a Conduit Blueprint mesh for Ascent.
 *
 * Low-order meshes: one vertex per solver node. The solver's fields are
 * copied into contiguous arrays: VTK-m's rendering cannot use strided views
 * of the interleaved solution.
 * High-order meshes: every cell is sampled at (n+1)^dim points uniformly
 * spaced in its natural coordinates and split into n^dim linear sub-cells
 * (n: high_order_refinement, or the cell's polynomial degree), using the
 * solver's create_donor_frac weights. Hole cells (and fringe cells, by
 * request) are left out of the topology.
 */
#pragma once
#include <conduit.hpp>

#include <deque>
#include <set>
#include <string>
#include <vector>

#include "settings.hpp"
#include "wake3d_insitu.h"

namespace wake3d::insitu {

class BlueprintMesh {
 public:
  /** A new mesh (after a regrid): drops the high-order sample cache. */
  void set_mesh(const wake3d_insitu_mesh& m);
  bool has_mesh() const { return has_mesh_; }
  const wake3d_insitu_mesh& mesh() const { return m_; }

  /** Builds the Blueprint mesh with \p fields (published names, see
   *  is_known_variable). The node keeps pointers to this object's buffers and
   *  the solver's arrays: it is valid until the next build or set_mesh.
   *  Returns the number of cells (0: publish an empty node). */
  long build(conduit::Node& out, const Settings& s, const std::set<std::string>& fields, int step, int domain);

  /** Total sample points and sub-cells of the high-order cache (tests). */
  std::size_t high_order_points() const { return ho_npts_; }

 private:
  struct HoCell {
    int id;     ///< 1-based cell number for the solver callbacks
    int type;   ///< WAKE3D cell type (0 tri .. 5 hex)
    int block_cell;  ///< cell within its type block
    int n;      ///< sub-cells per edge (0: sampled at the vertices only)
    long first_point;
  };
  void sample_high_order(int refinement);
  void check_natural_coordinates();
  void node_point(int type, const int* nodes, const double* rst, double* x) const;

  wake3d_insitu_mesh m_{};
  bool has_mesh_ = false;

  // high-order sample cache (rebuilt after set_mesh or a refinement change)
  int ho_refinement_ = -1;
  bool ho_invert_ = false;  ///< natural coordinates from the solver's inclusion test
  std::vector<HoCell> ho_cells_;
  std::vector<double> ho_rst_;  ///< 3 per sample point
  long ho_npts_ = 0;

  // buffers referenced by the last built node
  std::vector<double> x_, y_, z_, q_;
  std::vector<double> velocity_, pressure_, mach_;
  std::deque<std::vector<double>> copies_;  ///< solver fields, contiguous (deque: never moved)
  std::vector<int> conn_, shapes_, sizes_, offsets_, iblank_, group_, rank_;
};

}  // namespace wake3d::insitu
