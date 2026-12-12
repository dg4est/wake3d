/**
 * \file   turbulence.hpp
 * \brief  Exchange of turbulence model variables between the grids
 *         (accept_turbulence<g>), next to the flow solution's exchange.
 */
#pragma once

#include <vector>

#include "wake3d/mesh.hpp"
#include "wake3d/mpi.hpp"

namespace wake3d {

class SolverPlugin;
class TiogaPlugin;

/** A solver's turbulence variables (driver_interface_get_turb_data). */
struct TurbulenceView {
  int nvar = 0;    ///< model equations (0: laminar, inviscid or no such function)
  int stride = 1;  ///< values stored per node
  int model = 0;   ///< 4 Spalart-Allmaras, 5 k-omega, 6 SST, 7 DES (Spalart-Allmaras)
  double* values = nullptr;  ///< stride per node, in the order of the flow solution
};

/** Models with the same variables have the same family: DES is
 *  Spalart-Allmaras with another length scale. 0: no model. */
constexpr int turbulence_family(int model) { return model == 7 ? 4 : model; }

/** Receptor nodes of the accepting groups take the turbulence variables of a
 *  donor that runs the same model family. A donor without them (another model,
 *  laminar, LES) gives nothing: the receptor then takes the group's prescribed
 *  values, or keeps its own.
 *
 *  Each family is one more TIOGA data update, with records as long as the flow
 *  solution's: high-order solvers' receptor callbacks always convert that many
 *  fields. The last field is 1 where the donor has the variables and 0 where
 *  it does not, so the received values are divided by it. */
class TurbulenceExchange {
 public:
  /** Collective; throws if this group accepts and its solver cannot. */
  TurbulenceExchange(const mpi::Comm& comm, const TiogaPlugin& tioga, const SolverPlugin& solver, int nfield,
                     int group, bool high_order, bool accept, std::vector<double> prescribed);

  /** A new mesh: sizes the exchange buffer. */
  void set_mesh(const MeshView& mesh);
  /** Collective; nothing to do if no group accepts. */
  void update(const MeshView& mesh);

 private:
  const mpi::Comm& comm_;
  const TiogaPlugin& tioga_;
  const SolverPlugin& solver_;
  int nfield_;
  bool accept_;
  std::vector<double> prescribed_;  ///< empty: keep the receptor's own values
  int family_ = 0;                  ///< this rank's model family
  std::vector<int> families_;       ///< of the accepting groups, the same on every rank
  std::vector<double> buffer_;      ///< nfield per node (or per mode, high order)
  bool reported_ = false;
};

}  // namespace wake3d
