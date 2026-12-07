/**
 * \file   insitu_plugin.hpp
 * \brief  The in-situ visualization library (libwake3d_insitu.so), loaded with
 *         dlopen through its C interface (wake3d_insitu.h). A failure in the
 *         visualization is reported and never stops the simulation.
 */
#pragma once
#include <array>
#include <filesystem>
#include <string>

#include "wake3d/mesh.hpp"
#include "wake3d/mpi.hpp"
#include "wake3d/shared_library.hpp"
#include "wake3d_insitu.h"

namespace wake3d {

class InsituPlugin {
 public:
  /** Loads \p library and starts it on \p comm with the in-situ input file
   *  \p input (absolute path). */
  InsituPlugin(const std::string& library, const mpi::Comm& comm, const std::filesystem::path& input);
  ~InsituPlugin();
  InsituPlugin(const InsituPlugin&) = delete;
  InsituPlugin& operator=(const InsituPlugin&) = delete;

  /** After every regrid. \p mesh must stay valid until the next call. */
  void set_mesh(const MeshView& mesh, int nfield, int group, const std::array<double, 3>& translation,
                const std::string& solver_name);
  /** Every time step: re-reads the in-situ input if it changed and runs the
   *  visualizations due. */
  void execute(int step, bool final_step);
  /** Stops the library (Ascent); called before the solvers shut down. */
  void finalize() noexcept;

 private:
  SharedLibrary lib_;
  int (*initialize_)(int, const char*) = nullptr;
  int (*set_mesh_)(const wake3d_insitu_mesh*) = nullptr;
  int (*execute_)(int, int) = nullptr;
  void (*finalize_)() = nullptr;
  bool open_ = false;
  std::string solver_name_;
};

}  // namespace wake3d
