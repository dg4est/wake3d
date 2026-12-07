// MPI tests: neighbor discovery and exchange on any number of ranks.
#include <algorithm>
#include <cstdio>
#include <vector>

#include "wake3d/mpi.hpp"
#include "wake3d/sparse_exchange.hpp"

using namespace wake3d;

int main(int argc, char** argv) {
  mpi::Environment env(argc, argv);
  int failures = 0;
  {
    const auto world = mpi::Comm::world();
    const auto comm = world.dup();
    const int p = comm.size(), r = comm.rank();

    // rank r sends to ranks (r+1) and (r+3) mod p, and to itself when r is even
    for (int round = 0; round < 3; ++round) {
      std::vector<int> dests = {(r + 1) % p, (r + 3) % p};
      if (r % 2 == 0) dests.push_back(r);
      if (round == 2) dests.clear();  // nobody sends
      std::sort(dests.begin(), dests.end());
      dests.erase(std::unique(dests.begin(), dests.end()), dests.end());

      const auto sources = mpi::discover_sources(comm, dests, 100 + round);

      std::vector<int> expect;
      if (round < 2) {
        for (int s = 0; s < p; ++s) {
          std::vector<int> ds = {(s + 1) % p, (s + 3) % p};
          if (s % 2 == 0) ds.push_back(s);
          if (std::find(ds.begin(), ds.end(), r) != ds.end()) expect.push_back(s);
        }
      }
      if (sources != expect) {
        std::fprintf(stderr, "rank %d round %d: wrong sources\n", r, round);
        ++failures;
      }

      // each sender sends (sender, dest, payload of sender+1 values)
      std::vector<std::vector<double>> bufs;
      for (int d : dests) {
        std::vector<double> b = {double(r), double(d)};
        b.resize(static_cast<std::size_t>(r + 3), 7.0);
        bufs.push_back(b);
      }
      std::vector<std::span<const double>> spans(bufs.begin(), bufs.end());
      const auto got = mpi::neighbor_exchange<double>(comm, dests, spans, sources, 200);
      for (std::size_t j = 0; j < sources.size(); ++j) {
        const auto& g = got[j];
        if (g.size() != static_cast<std::size_t>(sources[j] + 3) || g[0] != sources[j] || g[1] != r) {
          std::fprintf(stderr, "rank %d: bad payload from %d\n", r, sources[j]);
          ++failures;
        }
      }
    }

    // allgatherv in rank order
    std::vector<int> mine(static_cast<std::size_t>(r), r);
    const auto all = comm.allgatherv<int>(mine);
    std::size_t k = 0;
    for (int s = 0; s < p; ++s)
      for (int i = 0; i < s; ++i)
        if (all.at(k++) != s) ++failures;

    failures = comm.max(failures);
    if (comm.is_root()) std::printf(failures ? "mpi tests FAILED\n" : "all mpi tests passed (%d ranks)\n", p);
  }
  return failures ? 1 : 0;
}
