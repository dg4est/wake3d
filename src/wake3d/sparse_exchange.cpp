#include "wake3d/sparse_exchange.hpp"

#include <algorithm>

namespace wake3d::mpi {

std::vector<int> discover_sources(const Comm& comm, std::span<const int> dests, int tag) {
  std::vector<MPI_Request> sends(dests.size());
  for (std::size_t i = 0; i < dests.size(); ++i) {
    MPI_Issend(nullptr, 0, MPI_BYTE, dests[i], tag, comm.get(), &sends[i]);
  }

  std::vector<int> sources;
  MPI_Request barrier = MPI_REQUEST_NULL;
  bool barrier_started = false;
  for (;;) {
    int flag = 0;
    MPI_Status status;
    MPI_Iprobe(MPI_ANY_SOURCE, tag, comm.get(), &flag, &status);
    if (flag) {
      MPI_Recv(nullptr, 0, MPI_BYTE, status.MPI_SOURCE, tag, comm.get(), MPI_STATUS_IGNORE);
      sources.push_back(status.MPI_SOURCE);
    }
    if (barrier_started) {
      int done = 0;
      MPI_Test(&barrier, &done, MPI_STATUS_IGNORE);
      if (done) break;
    } else {
      int all_sent = 0;
      MPI_Testall(static_cast<int>(sends.size()), sends.data(), &all_sent, MPI_STATUSES_IGNORE);
      if (all_sent) {
        MPI_Ibarrier(comm.get(), &barrier);
        barrier_started = true;
      }
    }
  }
  std::sort(sources.begin(), sources.end());
  return sources;
}

}  // namespace wake3d::mpi
