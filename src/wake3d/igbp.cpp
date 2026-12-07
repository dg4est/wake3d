#include "wake3d/igbp.hpp"

#include "wake3d/p4est_search.hpp"
#include "wake3d/solver_plugin.hpp"
#include "wake3d/sparse_exchange.hpp"

namespace wake3d {
namespace {
constexpr int kTagIgbp = 7200;  // and +1
}

IgbpGather::IgbpGather(const mpi::Comm& comm, const SolverPlugin& solver, int dim)
    : comm_(comm), solver_(solver), dim_(dim) {}

void IgbpGather::fetch_local() { solver_.get_igbp_data(n_local_, index_, dx_local_); }

std::vector<double> IgbpGather::pack_local(std::span<const double> xyz) const {
  const std::size_t d = static_cast<std::size_t>(dim_);
  std::vector<double> out(4 * static_cast<std::size_t>(n_local_));
  for (int i = 0; i < n_local_; ++i) {
    const std::size_t node = static_cast<std::size_t>(index_[i] - 1);
    double* p = &out[4 * static_cast<std::size_t>(i)];
    p[0] = xyz[d * node + 0];
    p[1] = xyz[d * node + 1];
    p[2] = (dim_ == 3) ? xyz[d * node + 2] : 0.0;
    p[3] = dx_local_[i];
  }
  return out;
}

void IgbpGather::unpack(const std::vector<double>& packed) {
  const std::size_t n = packed.size() / 4;
  x_.resize(n);
  y_.resize(n);
  z_.resize(n);
  dx_.resize(n);
  for (std::size_t i = 0; i < n; ++i) {
    x_[i] = packed[4 * i + 0];
    y_[i] = packed[4 * i + 1];
    z_[i] = packed[4 * i + 2];
    dx_[i] = packed[4 * i + 3];
  }
}

void IgbpGather::gather_all(std::span<const double> xyz) {
  const auto local = pack_local(xyz);
  unpack(comm_.allgatherv<double>(local));
}

void IgbpGather::gather_overlapping(std::span<const double> xyz, const P4estSearch& search) {
  if (!search.built()) {
    gather_all(xyz);
    return;
  }
  const auto local = pack_local(xyz);
  const auto& sends = search.send_ranks();
  const auto& recvs = search.recv_ranks();
  std::vector<std::span<const double>> bufs(sends.size(), std::span<const double>(local));
  const auto recv = mpi::neighbor_exchange<double>(comm_, sends, bufs, recvs, kTagIgbp);

  if (!sends.empty()) {
    unpack(local);  // a near-body rank keeps its own points
    return;
  }
  std::vector<double> packed;
  for (const auto& r : recv) packed.insert(packed.end(), r.begin(), r.end());
  unpack(packed);
}

void IgbpGather::regrid() {
  solver_.igbp_regrid(count(), x_.data(), y_.data(), z_.data(), dx_.data());
}

}  // namespace wake3d
