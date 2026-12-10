/**
 * \file   mesh.hpp
 * \brief  A solver's mesh as the driver sees it: non-owning views of the
 *         solver's arrays, sorted into one block per cell type.
 */
#pragma once

#include <array>
#include <optional>
#include <span>
#include <vector>

namespace wake3d {

enum class CellType : int { Tri = 0, Quad, Tet, Pyramid, Prism, Hex };
inline constexpr int kNumCellTypes = 6;

constexpr int nodes_per_cell(CellType t) {
  constexpr int n[] = {3, 4, 4, 5, 6, 8};
  return n[static_cast<int>(t)];
}
constexpr const char* cell_name(CellType t) {
  constexpr const char* n[] = {"triangle", "quadrilateral", "tetrahedron", "pyramid", "prism", "hexahedron"};
  return n[static_cast<int>(t)];
}
/** The cell type with \p nv vertices in dimension \p dim (2D: 3,4; 3D: 4,5,6,8). */
std::optional<CellType> cell_type_from_vertices(int dim, int nv);

/** Faces of a cell type: vertex indices in cyclic order, -1 for unused. 2D
 *  cells have edges (2 vertices) as their faces. */
struct CellFaces {
  int nfaces = 0;
  std::array<std::array<int, 4>, 6> face{};
  int face_vertices(int f) const { return face[f][2] < 0 ? 2 : (face[f][3] < 0 ? 3 : 4); }
};
const CellFaces& cell_faces(CellType t);

/** The solver callbacks TIOGA uses for high-order overset, and the basis
 *  evaluation used by visualization. */
using CreateDonorFracFn = void(int*, double*, int*, int*, double*, double*, int*);
struct HighOrderCallbacks {
  void* count_receptor_nodes = nullptr;
  void* create_receptor_nodes = nullptr;
  void* donor_inclusion_test = nullptr;
  CreateDonorFracFn* create_donor_frac = nullptr;
  void* convert_to_receptor_coefficients = nullptr;
};

/** One of the solver's sliding boundaries on this rank: its id in the solver's
 *  mesh and its nodes (1-based, solver memory; may be empty on this rank). */
struct SlidingSet {
  int id = 0;
  int nnodes = 0;
  int* nodes = nullptr;
};

struct CellBlock {
  int count = 0;
  int* conn = nullptr;  ///< 1-based node numbers, nodes_per_cell per cell (solver memory)
};

/** A view of one solver's mesh and solution. Nothing here is owned. */
struct MeshView {
  int dim = 3;
  int body_tag = 0;
  int nnode = 0;
  int nwbc = 0;  ///< wall boundary nodes
  int nobc = 0;  ///< outer (overset) boundary nodes

  double* soln = nullptr;   ///< nfield per node (or per mode, high order)
  double* xgeom = nullptr;  ///< dim per node, untranslated
  int* iblank = nullptr;    ///< per node
  int* iwbcnode = nullptr;  ///< 1-based
  int* iobcnode = nullptr;  ///< 1-based
  int* iblank_cell = nullptr;  ///< high-order solvers only

  std::array<CellBlock, kNumCellTypes> blocks{};
  HighOrderCallbacks high_order;
  std::vector<SlidingSet> sliding;  ///< from driver_interface_get_sliding_*, if the solver has them

  CellBlock& block(CellType t) { return blocks[static_cast<int>(t)]; }
  const CellBlock& block(CellType t) const { return blocks[static_cast<int>(t)]; }
  long total_cells() const;
  bool is_high_order() const { return iblank_cell != nullptr; }
};

}  // namespace wake3d
