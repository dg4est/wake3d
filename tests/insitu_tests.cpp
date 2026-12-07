// Unit tests of the in-situ input file parser (no MPI, no Ascent).
#include <cstdio>
#include <fstream>
#include <sstream>
#include <string>

#include "settings.hpp"

using namespace wake3d::insitu;

namespace {

int g_failures = 0;

#define CHECK(cond)                                                                   \
  do {                                                                                \
    if (!(cond)) {                                                                    \
      std::fprintf(stderr, "%s:%d: CHECK failed: %s\n", __FILE__, __LINE__, #cond);  \
      ++g_failures;                                                                   \
    }                                                                                 \
  } while (0)

bool has_error(const ParseResult& r, const std::string& text) {
  for (const auto& e : r.errors) {
    if (e.find(text) != std::string::npos) return true;
  }
  return false;
}

void test_full_file() {
  const auto r = parse_settings(
      "# in-situ settings\n"
      "output_directory: viz\n"
      "gamma: 1.3\n"
      "blanking: hole_fringe\n"
      "high_order_refinement: 3\n"
      "variables: density, mach\n"
      "\n"
      "geometry: plane      # a slice\n"
      "label: midplane\n"
      "center: 0 0 0.5\n"
      "normal: 0, 0, 1\n"
      "frequency: 10\n"
      "output: extract image\n"
      "image_variable: pressure\n"
      "image_size: 800 600\n"
      "color_range: 0.5 1.5\n"
      "camera_position: 0 0 10\n"
      "geometry: isosurface\n"
      "variable: qcriterion\n"
      "values: 0.1 1\n"
      "variables: mach vorticity\n"
      "frequency: -1\n"
      "geometry: volume\n"
      "start_step: 100\n"
      "end_step: 200\n"
      "geometry: actions\n"
      "label: mine\n"
      "file: actions.yaml\n",
      3, 5);
  CHECK(r.errors.empty());
  for (const auto& e : r.errors) std::fprintf(stderr, "  %s\n", e.c_str());
  if (!r.settings) return;
  const Settings& s = *r.settings;
  CHECK(s.output_directory == "viz");
  CHECK(s.gamma == 1.3);
  CHECK(s.blanking == Blanking::HoleFringe);
  CHECK(s.high_order_refinement == 3);
  CHECK(s.variables.size() == 2);
  CHECK(s.geometries.size() == 4);
  const auto& p = s.geometries[0];
  CHECK(p.type == GeometryType::Plane && p.label == "midplane" && p.center[2] == 0.5 && p.normal[2] == 1.0);
  CHECK(p.extract && p.image && p.image_variable == "pressure" && p.image_size[0] == 800);
  CHECK(p.color_range && (*p.color_range)[1] == 1.5 && p.camera.position && !p.camera.up);
  CHECK(p.variables == s.variables);  // the global list
  CHECK(p.due(10, false) && !p.due(11, false) && p.due(11, true));
  const auto& iso = s.geometries[1];
  CHECK(iso.label == "isosurface2");  // default label: type + index
  CHECK(iso.variable == "qcriterion" && iso.values.size() == 2 && iso.variables.size() == 2);
  CHECK(!iso.due(10, false) && iso.due(11, true));
  const auto& vol = s.geometries[2];
  CHECK(!vol.due(99, false) && vol.due(100, false) && !vol.due(201, true));
  CHECK(s.geometries[3].type == GeometryType::Actions && s.geometries[3].file == "actions.yaml");
}

void test_errors() {
  // every error is reported with its line; nothing is returned
  const auto r = parse_settings(
      "gamma: 0.9\n"                   // 1: bad value
      "colour: red\n"                  // 2: unknown global key
      "geometry: plane\n"              // 3: missing center
      "normal: 0 0 0\n"                // 4: zero normal (reported at 3)
      "radius: 2\n"                    // 5: not a plane key
      "geometry: isosurface\n"         // 6: missing values
      "variable: velocity\n"           // 7: vector
      "geometry: cone\n"               // 8: unknown type
      "geometry: box\n"                // 9
      "lo: 0 0 0\n"                    // 10
      "hi: 1 -1 1\n"                   // 11: lo >= hi (reported at 9)
      "frequency: often\n"             // 12: not an integer
      "frequency: 3\n"                 // 13: repeated
      "geometry: volume\n"             // 14
      "label: a/b\n"                   // 15: bad label
      "variables: density temperature\n"  // 16: unknown variable
      "this line has no colon\n",      // 17
      3, 5);
  CHECK(!r.settings);
  CHECK(has_error(r, "line 1: gamma"));
  CHECK(has_error(r, "line 2: colour"));
  CHECK(has_error(r, "line 3: geometry plane needs \"center:\""));
  CHECK(has_error(r, "plane normal is zero"));
  CHECK(has_error(r, "line 5: radius: not a key of a plane"));
  CHECK(has_error(r, "line 6: geometry isosurface needs \"values:\""));
  CHECK(has_error(r, "line 7: variable: must be a scalar"));
  CHECK(has_error(r, "line 8: geometry: unknown type 'cone'"));
  CHECK(has_error(r, "line 9: box lo must be below hi"));
  CHECK(has_error(r, "line 12: frequency: 'often'"));
  CHECK(has_error(r, "line 13: frequency: repeated"));
  CHECK(has_error(r, "line 15: label"));
  CHECK(has_error(r, "line 16: variables: unknown variable 'temperature'"));
  CHECK(has_error(r, "line 17: expected \"key: value\""));
}

void test_dimension_and_fields() {
  CHECK(has_error(parse_settings("geometry: plane\ncenter: 0 0 0\nnormal: 0 0 1\n", 2, 4), "need a 3D mesh"));
  // 2D centers and boxes take 2 values
  CHECK(parse_settings("geometry: sphere\ncenter: 1 2\nradius: 3\n", 2, 4).settings.has_value());
  CHECK(has_error(parse_settings("geometry: sphere\ncenter: 1 2 3\nradius: 3\n", 2, 4), "expected 2 value"));
  // raw solver fields exist up to nfield-1
  CHECK(parse_settings("variables: field0 field5\n", 3, 6).settings.has_value());
  CHECK(!parse_settings("variables: field6\n", 3, 6).settings.has_value());
  CHECK(!parse_settings("variables: field01\n", 3, 6).settings.has_value());
  // duplicate labels
  CHECK(has_error(parse_settings("geometry: volume\nlabel: a\ngeometry: volume\nlabel: a\n", 3, 5), "used twice"));
  // an image needs a scalar
  CHECK(has_error(parse_settings("geometry: volume\nvariables: velocity\noutput: image\n", 3, 5),
                  "needs \"image_variable:\""));
  // empty file: no geometries, valid
  const auto e = parse_settings("", 3, 5);
  CHECK(e.settings && e.settings->geometries.empty());
  // a file cut in the middle of a line (being written) is an error, not a crash
  CHECK(!parse_settings("geometry: plane\ncenter: 0 0", 3, 5).settings.has_value());
}

void test_example_file() {
  std::ifstream in(WAKE3D_EXAMPLE_INSITU);
  CHECK(in.good());
  std::stringstream ss;
  ss << in.rdbuf();
  const auto r = parse_settings(ss.str(), 3, 5);
  for (const auto& e : r.errors) std::fprintf(stderr, "  example: %s\n", e.c_str());
  CHECK(r.settings && r.settings->geometries.size() == 3);
}

}  // namespace

int main() {
  test_example_file();
  test_full_file();
  test_errors();
  test_dimension_and_fields();
  if (g_failures) {
    std::fprintf(stderr, "%d check(s) failed\n", g_failures);
    return 1;
  }
  std::printf("all in-situ unit tests passed\n");
  return 0;
}
