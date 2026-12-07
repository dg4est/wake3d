/**
 * \file   settings.hpp
 * \brief  The in-situ input file (input.insitu): global settings and a list
 *         of sampling geometries, in the spirit of FUN3D's
 *         &sampling_parameters. Parsing never throws: errors are returned
 *         with their line numbers so a bad edit during a run can be reported
 *         while the previous settings stay in use.
 *
 * Syntax: "key: value" lines as in input.wake3d ("#" starts a comment, values
 * are separated by spaces or commas). "geometry: <type>" starts a geometry;
 * the keys after it belong to it. Keys before the first geometry are global.
 */
#pragma once
#include <array>
#include <climits>
#include <optional>
#include <string>
#include <string_view>
#include <vector>

namespace wake3d::insitu {

enum class GeometryType { Volume, Plane, Isosurface, Threshold, Box, Sphere, Actions };
enum class Blanking { None, Hole, HoleFringe };

const char* geometry_name(GeometryType t);

/** Variables the library can output, beyond the solver's raw fields
 *  ("field0", "field1", ...). */
bool is_vector_variable(std::string_view name);
bool is_known_variable(std::string_view name, int nfield);

struct Camera {
  std::optional<std::array<double, 3>> position, look_at, up;
  std::optional<double> zoom;
};

struct Geometry {
  GeometryType type = GeometryType::Volume;
  std::string label;
  int line = 0;  ///< line of its "geometry:" key

  int frequency = 1;  ///< every N steps; -1: last step only; 0: off
  int start_step = 0;
  int end_step = INT_MAX;
  std::vector<std::string> variables;  ///< empty: the global list

  bool extract = true;  ///< Blueprint HDF5 (VisIt, ParaView via the Blueprint reader)
  bool image = false;   ///< PNG rendered by Ascent
  std::string image_variable;
  std::array<int, 2> image_size{1024, 1024};
  std::optional<std::array<double, 2>> color_range;
  Camera camera;

  std::array<double, 3> center{0.0, 0.0, 0.0};  ///< plane, sphere
  std::array<double, 3> normal{0.0, 0.0, 1.0};  ///< plane
  std::array<double, 3> lo{0.0, 0.0, 0.0}, hi{0.0, 0.0, 0.0};  ///< box
  double radius = 1.0;                          ///< sphere
  bool keep_inside = true;                      ///< box, sphere
  std::string variable;                         ///< isosurface, threshold
  std::vector<double> values;                   ///< isosurface values; threshold [lo, hi]
  std::string file;  ///< actions: an Ascent actions file (YAML or JSON), re-read when it changes

  /** Whether this geometry is due at \p step. */
  bool due(int step, bool final_step) const;
};

struct Settings {
  std::string output_directory = "insitu";
  double gamma = 1.4;
  Blanking blanking = Blanking::Hole;
  int high_order_refinement = 0;  ///< sub-cells per edge; 0: the polynomial degree
  std::vector<std::string> variables{"density", "velocity", "pressure", "mach"};
  std::vector<Geometry> geometries;
};

struct ParseResult {
  std::optional<Settings> settings;  ///< set when there are no errors
  std::vector<std::string> errors;   ///< "line N: ..."
  std::vector<std::string> warnings;
};

/** Parses the text of an in-situ input file for a mesh of dimension \p dim
 *  with \p nfield solution fields. */
ParseResult parse_settings(std::string_view text, int dim, int nfield);

}  // namespace wake3d::insitu
