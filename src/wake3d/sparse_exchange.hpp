/**
 * \file   sparse_exchange.hpp
 * \brief  Point-to-point exchanges between a few neighbor ranks, without any
 *         collective whose cost grows with the number of ranks.
 */
#pragma once

#include <span>
#include <vector>

#include "wake3d/mpi.hpp"

namespace wake3d::mpi {

/** The ranks that list this rank among their \p dests, sorted. Uses the
 *  nonblocking consensus algorithm (NBX: synchronous sends, then a
 *  nonblocking barrier), so its cost depends on the number of neighbors, not
 *  on the number of ranks. \p tag must not be in use on \p comm. */
std::vector<int> discover_sources(const Comm& comm, std::span<const int> dests, int tag);

/** Sends sends[i] to dests[i] and receives one buffer from each of
 *  \p sources, in that order. Every rank must know its sources (see
 *  discover_sources). Uses tags \p tag and \p tag + 1. */
template <class T>
std::vector<std::vector<T>> neighbor_exchange(const Comm& comm, std::span<const int> dests,
                                              const std::vector<std::span<const T>>& sends,
                                              std::span<const int> sources, int tag) {
  std::vector<MPI_Request> req;
  req.reserve(dests.size() + sources.size());

  std::vector<int> rcount(sources.size(), 0);
  std::vector<int> scount(dests.size(), 0);
  for (std::size_t j = 0; j < sources.size(); ++j) {
    req.emplace_back();
    MPI_Irecv(&rcount[j], 1, MPI_INT, sources[j], tag, comm.get(), &req.back());
  }
  for (std::size_t i = 0; i < dests.size(); ++i) {
    scount[i] = static_cast<int>(sends[i].size());
    req.emplace_back();
    MPI_Isend(&scount[i], 1, MPI_INT, dests[i], tag, comm.get(), &req.back());
  }
  MPI_Waitall(static_cast<int>(req.size()), req.data(), MPI_STATUSES_IGNORE);
  req.clear();

  std::vector<std::vector<T>> recv(sources.size());
  for (std::size_t j = 0; j < sources.size(); ++j) {
    recv[j].resize(static_cast<std::size_t>(rcount[j]));
    req.emplace_back();
    MPI_Irecv(recv[j].data(), rcount[j], datatype<T>(), sources[j], tag + 1, comm.get(), &req.back());
  }
  for (std::size_t i = 0; i < dests.size(); ++i) {
    req.emplace_back();
    MPI_Isend(sends[i].data(), scount[i], datatype<T>(), dests[i], tag + 1, comm.get(), &req.back());
  }
  MPI_Waitall(static_cast<int>(req.size()), req.data(), MPI_STATUSES_IGNORE);
  return recv;
}

}  // namespace wake3d::mpi
