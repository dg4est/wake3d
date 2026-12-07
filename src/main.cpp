/**
 * \file   main.cpp
 * \brief  wake3d.mpi [input file]   (default input.wake3d)
 */
#include <cstdio>
#include <exception>

#include "wake3d/driver.hpp"
#include "wake3d/log.hpp"
#include "wake3d/mpi.hpp"

int main(int argc, char** argv) {
  wake3d::mpi::Environment env(argc, argv);
  const auto world = wake3d::mpi::Comm::world();
  wake3d::log::set_rank(world.rank());

  try {
    wake3d::Driver driver(argc, argv);

    // total run time (time steps + solution output), over all ranks
    world.barrier();
    const double ts = wake3d::mpi::wtime();
    driver.run();
    world.barrier();
    const double te = wake3d::mpi::wtime();
    wake3d::log::info(" [wake3d] Total runtime: %f sec (%f hrs)", te - ts, (te - ts) / 3600.0);
  } catch (const wake3d::Error& e) {
    if (e.collective()) {
      // every rank raised it: report once and finalize normally
      if (world.is_root()) std::fprintf(stderr, "\x1B[1;31m[wake3d] ERROR: %s\x1B[0m\n", e.what());
      return 1;
    }
    wake3d::log::rank_error("%s", e.what());
    MPI_Abort(MPI_COMM_WORLD, 1);
  } catch (const std::exception& e) {
    wake3d::log::rank_error("%s", e.what());
    MPI_Abort(MPI_COMM_WORLD, 1);
  }
  return 0;
}
