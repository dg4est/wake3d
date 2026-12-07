#include "actions.hpp"

namespace wake3d::insitu {
namespace {

/** Ascent wants x, y and z also for 2D meshes: z = \p z2d there. */
void xyz(conduit::Node& n, const std::array<double, 3>& v, int dim, double z2d = 0.0) {
  n["x"] = v[0];
  n["y"] = v[1];
  n["z"] = dim == 3 ? v[2] : z2d;
}

bool needs(const Geometry& g, const char* derived) {
  for (const auto& v : g.variables) {
    if (v == derived) return true;
  }
  return g.image_variable == derived || g.variable == derived;
}

}  // namespace

std::set<std::string> published_fields(const Settings& s, const std::vector<const Geometry*>& due) {
  std::set<std::string> f;
  for (const Geometry* g : due) {
    const auto& vars = g->type == GeometryType::Actions ? s.variables : g->variables;
    f.insert(vars.begin(), vars.end());
    if (g->type == GeometryType::Actions) f.insert(g->variables.begin(), g->variables.end());
    if (!g->image_variable.empty()) f.insert(g->image_variable);
    if (!g->variable.empty()) f.insert(g->variable);
  }
  if (f.count("vorticity") || f.count("qcriterion")) f.insert("velocity");
  return f;
}

std::filesystem::path geometry_directory(const std::filesystem::path& output, const Geometry& g) {
  return output / g.label;
}

void build_actions(conduit::Node& actions, const std::vector<const Geometry*>& due, const std::filesystem::path& output,
                   int dim, const std::map<std::string, conduit::Node>& user) {
  conduit::Node pipelines, scenes, extracts;
  for (const Geometry* gp : due) {
    const Geometry& g = *gp;
    if (g.type == GeometryType::Actions) {
      const auto it = user.find(g.label);
      if (it == user.end()) continue;
      for (conduit::index_t i = 0; i < it->second.number_of_children(); ++i) actions.append().set(it->second.child(i));
      continue;
    }
    // pipelines, scenes and extracts share Ascent's names: prefix them
    const std::string pipe = "pl_" + g.label;
    conduit::Node filters;
    int nf = 0;
    auto add = [&](const char* type) -> conduit::Node& {
      auto& f = filters["f" + std::to_string(nf++)];
      f["type"] = type;
      return f["params"];
    };
    if (needs(g, "vorticity")) {
      auto& p = add("vorticity");
      p["field"] = "velocity";
      p["output_name"] = "vorticity";
    }
    if (needs(g, "qcriterion")) {
      auto& p = add("qcriterion");
      p["field"] = "velocity";
      p["output_name"] = "qcriterion";
    }
    switch (g.type) {
      case GeometryType::Plane: {
        auto& p = add("slice");
        xyz(p["point"], g.center, 3);
        xyz(p["normal"], g.normal, 3);
        break;
      }
      case GeometryType::Isosurface: {
        auto& p = add("contour");
        p["field"] = g.variable;
        p["iso_values"].set(g.values);
        break;
      }
      case GeometryType::Threshold: {
        auto& p = add("threshold");
        p["field"] = g.variable;
        p["min_value"] = g.values.at(0);
        p["max_value"] = g.values.at(1);
        break;
      }
      case GeometryType::Box: {
        auto& p = add("clip");
        xyz(p["box/min"], g.lo, dim, -1.0);
        xyz(p["box/max"], g.hi, dim, 1.0);
        p["invert"] = g.keep_inside ? "true" : "false";  // Ascent's clip removes the inside
        break;
      }
      case GeometryType::Sphere: {
        auto& p = add("clip");
        xyz(p["sphere/center"], g.center, dim);
        p["sphere/radius"] = g.radius;
        p["invert"] = g.keep_inside ? "true" : "false";  // Ascent's clip removes the inside
        break;
      }
      case GeometryType::Volume:
      case GeometryType::Actions:
        break;
    }
    const bool piped = nf > 0;
    if (piped) pipelines[pipe].set(filters);

    const auto dir = geometry_directory(output, g);
    if (g.extract) {
      auto& e = extracts["ex_" + g.label];
      e["type"] = "relay";
      if (piped) e["pipeline"] = pipe;
      e["params/path"] = (dir / g.label).string();
      e["params/protocol"] = "blueprint/mesh/hdf5";
      for (const auto& v : g.variables) e["params/fields"].append() = v;
    }
    if (g.image) {
      auto& sc = scenes["sc_" + g.label];
      auto& plot = sc["plots/p1"];
      plot["type"] = "pseudocolor";
      plot["field"] = g.image_variable;
      if (piped) plot["pipeline"] = pipe;
      if (g.color_range) {
        plot["min_value"] = (*g.color_range)[0];
        plot["max_value"] = (*g.color_range)[1];
      }
      auto& r = sc["renders/r1"];
      r["image_prefix"] = (dir / (g.label + "_%06d")).string();
      r["image_width"] = g.image_size[0];
      r["image_height"] = g.image_size[1];
      if (g.camera.position) r["camera/position"].set(g.camera.position->data(), 3);
      if (g.camera.look_at) r["camera/look_at"].set(g.camera.look_at->data(), 3);
      if (g.camera.up) r["camera/up"].set(g.camera.up->data(), 3);
      if (g.camera.zoom) r["camera/zoom"] = *g.camera.zoom;
    }
  }
  if (pipelines.number_of_children()) {
    auto& a = actions.append();
    a["action"] = "add_pipelines";
    a["pipelines"].set(pipelines);
  }
  if (scenes.number_of_children()) {
    auto& a = actions.append();
    a["action"] = "add_scenes";
    a["scenes"].set(scenes);
  }
  if (extracts.number_of_children()) {
    auto& a = actions.append();
    a["action"] = "add_extracts";
    a["extracts"].set(extracts);
  }
}

}  // namespace wake3d::insitu
