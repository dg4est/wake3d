#include "wake3d/mesh.hpp"

namespace wake3d {

std::optional<CellType> cell_type_from_vertices(int dim, int nv) {
  if (dim == 2) {
    if (nv == 3) return CellType::Tri;
    if (nv == 4) return CellType::Quad;
  } else if (dim == 3) {
    if (nv == 4) return CellType::Tet;
    if (nv == 5) return CellType::Pyramid;
    if (nv == 6) return CellType::Prism;
    if (nv == 8) return CellType::Hex;
  }
  return std::nullopt;
}

const CellFaces& cell_faces(CellType t) {
  static const CellFaces faces[kNumCellTypes] = {
      {3, {{{0, 1, -1, -1}, {1, 2, -1, -1}, {2, 0, -1, -1}}}},                                  // tri
      {4, {{{0, 1, -1, -1}, {1, 2, -1, -1}, {2, 3, -1, -1}, {3, 0, -1, -1}}}},                  // quad
      {4, {{{0, 1, 2, -1}, {0, 3, 1, -1}, {1, 3, 2, -1}, {0, 2, 3, -1}}}},                      // tet
      {5, {{{0, 1, 2, 3}, {0, 4, 1, -1}, {1, 4, 2, -1}, {3, 2, 4, -1}, {0, 3, 4, -1}}}},        // pyramid
      {5, {{{0, 1, 2, -1}, {0, 3, 4, 1}, {1, 4, 5, 2}, {0, 2, 5, 3}, {3, 5, 4, -1}}}},          // prism
      {6, {{{0, 1, 2, 3}, {0, 4, 5, 1}, {1, 5, 6, 2}, {2, 6, 7, 3}, {0, 3, 7, 4}, {4, 7, 6, 5}}}},  // hex
  };
  return faces[static_cast<int>(t)];
}

long MeshView::total_cells() const {
  long n = 0;
  for (const CellBlock& b : blocks) n += b.count;
  return n;
}

}  // namespace wake3d
