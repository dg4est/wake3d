/**
 * \file   actions.hpp
 * \brief  Ascent actions for the sampling geometries due at a step: one
 *         pipeline per geometry (derived fields, then the geometry's filter),
 *         a Blueprint HDF5 extract and/or a rendered image.
 */
#pragma once
#include <conduit.hpp>

#include <filesystem>
#include <map>
#include <set>
#include <string>
#include <vector>

#include "settings.hpp"

namespace wake3d::insitu {

/** The fields the mesh must publish for these geometries (vorticity and
 *  qcriterion are computed by Ascent from velocity). */
std::set<std::string> published_fields(const Settings& s, const std::vector<const Geometry*>& due);

/** The directory of a geometry's output files: <output>/<label>. */
std::filesystem::path geometry_directory(const std::filesystem::path& output, const Geometry& g);

/** Appends the actions of \p due to \p actions. \p user: the parsed actions
 *  files of "actions" geometries, by label. */
void build_actions(conduit::Node& actions, const std::vector<const Geometry*>& due, const std::filesystem::path& output,
                   int dim, const std::map<std::string, conduit::Node>& user);

}  // namespace wake3d::insitu
