#include "wake3d/turbulence.hpp"

#include <algorithm>
#include <array>
#include <cstdint>
#include <utility>

#include "wake3d/log.hpp"
#include "wake3d/solver_plugin.hpp"
#include "wake3d/tioga_plugin.hpp"

namespace wake3d {
namespace {

/** Length of the solution array TIOGA indexes for \p mesh: high-order solvers
 *  tell where each cell's modes are through their donor callback. */
std::size_t solution_size(const MeshView& mesh, int nfield) {
  const std::size_t nf = static_cast<std::size_t>(nfield);
  const HighOrderCallbacks& ho = mesh.high_order;
  if (!mesh.is_high_order() || !ho.count_receptor_nodes || !ho.create_donor_frac) {
    return nf * static_cast<std::size_t>(mesh.nnode);
  }
  auto* count = reinterpret_cast<void (*)(int*, int*)>(ho.count_receptor_nodes);
  std::size_t size = 0;
  std::vector<double> frac;
  for (int cell = 1; cell <= static_cast<int>(mesh.total_cells()); ++cell) {
    int nmodes = 0;
    count(&cell, &nmodes);
    frac.resize(std::max(frac.size(), static_cast<std::size_t>(nmodes)));
    double xyz[3] = {0.0, 0.0, 0.0}, rst[3] = {0.0, 0.0, 0.0};
    int nfrac = 0, index = 1, dimfrac = static_cast<int>(frac.size());
    ho.create_donor_frac(&cell, xyz, &nfrac, &index, frac.data(), rst, &dimfrac);
    size = std::max(size, static_cast<std::size_t>(index - 1) + nf * static_cast<std::size_t>(nfrac));
  }
  return size;
}

}  // namespace

TurbulenceExchange::TurbulenceExchange(const mpi::Comm& comm, const TiogaPlugin& tioga, const SolverPlugin& solver,
                                       int nfield, int group, bool high_order, bool accept,
                                       std::vector<double> prescribed)
    : comm_(comm),
      tioga_(tioga),
      solver_(solver),
      nfield_(nfield),
      accept_(accept),
      prescribed_(std::move(prescribed)) {
  if (!comm_.any(accept_)) return;

  // values at nodes only: a high-order solver counts as one without a model
  const TurbulenceView t = high_order ? TurbulenceView{} : solver_.turbulence();
  if (t.nvar > 0) family_ = turbulence_family(t.model);

  // every rank's {group, accepts, family, variables}, so all ranks find the same errors
  const std::array<int, 4> mine{group, accept_ ? 1 : 0, family_, t.nvar};
  std::vector<int> all(4 * static_cast<std::size_t>(comm_.size()));
  MPI_Allgather(mine.data(), 4, MPI_INT, all.data(), 4, MPI_INT, comm_.get());
  for (std::size_t i = 0; i < all.size(); i += 4) {
    const int g = all[i], family = all[i + 2], nvar = all[i + 3];
    if (!all[i + 1]) continue;
    if (nvar == 0) {
      throw Error(log::format("accept_turbulence%d: the solver of group %d has no turbulence variables "
                              "at nodes (driver_interface_get_turb_data "
                              "missing, no turbulence model, or a high-order solver)",
                              g, g),
                  true);
    }
    if (nvar >= nfield_) {
      throw Error(log::format("accept_turbulence%d: %d turbulence variables do not fit in number_fields - 1 = %d", g,
                              nvar, nfield_ - 1),
                  true);
    }
    for (std::size_t j = 0; j < all.size(); j += 4) {
      if (all[j + 2] == family && all[j + 3] != nvar) {
        throw Error(log::format("accept_turbulence%d: groups %d and %d run turbulence model family %d with %d and %d "
                                "variables",
                                g, g, all[j], family, nvar, all[j + 3]),
                    true);
      }
    }
    if (std::find(families_.begin(), families_.end(), family) == families_.end()) families_.push_back(family);
  }
  // the wrong number of prescribed values is an error on the group's ranks only
  const bool bad = accept_ && !prescribed_.empty() && static_cast<int>(prescribed_.size()) != t.nvar;
  const int bad_group = comm_.max(bad ? group : -1);
  if (bad_group >= 0) {
    throw Error(log::format("turbulence_value%d: needs one value for each turbulence variable of the group's solver",
                            bad_group),
                true);
  }
}

void TurbulenceExchange::set_mesh(const MeshView& mesh) {
  if (!families_.empty()) buffer_.resize(solution_size(mesh, nfield_));
}

void TurbulenceExchange::update(const MeshView& mesh) {
  if (families_.empty()) return;
  const TurbulenceView t = solver_.turbulence();  // the arrays may have moved
  const std::size_t nf = static_cast<std::size_t>(nfield_);
  const std::size_t nnode = static_cast<std::size_t>(mesh.nnode);
  const std::size_t nvar = static_cast<std::size_t>(t.nvar), stride = static_cast<std::size_t>(t.stride);

  // nodes that were holes and are field nodes now, if the flow variables' update
  // has just filled them
  std::vector<int> filled;
  const bool fill = tioga_.last_fill(filled);

  std::int64_t served = 0, unserved = 0;
  for (const int family : families_) {
    std::fill(buffer_.begin(), buffer_.end(), 0.0);
    const bool has = family_ == family;
    if (has) {
      for (std::size_t i = 0; i < nnode; ++i) {
        std::copy_n(t.values + stride * i, nvar, &buffer_[nf * i]);
        buffer_[nf * i + nf - 1] = 1.0;
      }
    }
    tioga_.data_update_no_faces(buffer_.data(), nfield_, fill);
    if (!has || !accept_) continue;

    const auto accept = [&](std::size_t i) {
      const double* in = &buffer_[nf * i];
      const double weight = in[nf - 1];
      double* out = t.values + stride * i;
      // a stencil can mix receptors with and without values: use the part that has them
      if (weight > 1.0e-6) {
        for (std::size_t k = 0; k < nvar; ++k) out[k] = in[k] / weight;
        ++served;
      } else {
        std::copy(prescribed_.begin(), prescribed_.end(), out);
        ++unserved;
      }
    };
    for (std::size_t i = 0; i < nnode; ++i) {
      if (mesh.iblank[i] == -1) accept(i);
    }
    for (const int i : filled) accept(static_cast<std::size_t>(i));
  }
  if (!reported_) {
    log::info(" [wake3d] turbulence exchange: %lld receptor nodes take a donor's values, %lld have a donor without "
              "their model",
              static_cast<long long>(comm_.sum(served)), static_cast<long long>(comm_.sum(unserved)));
    reported_ = true;
  }
}

}  // namespace wake3d
