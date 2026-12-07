#include "wake3d/mpi.hpp"

#include <utility>

namespace wake3d::mpi {

Environment::Environment(int& argc, char**& argv) { MPI_Init(&argc, &argv); }

Environment::~Environment() {
  int finalized = 0;
  MPI_Finalized(&finalized);
  if (!finalized) MPI_Finalize();
}

Comm Comm::world() { return wrap(MPI_COMM_WORLD); }

Comm Comm::wrap(MPI_Comm c) {
  Comm out;
  out.comm_ = c;
  out.owned_ = false;
  out.query();
  return out;
}

Comm::Comm(Comm&& o) noexcept
    : comm_(std::exchange(o.comm_, MPI_COMM_NULL)),
      owned_(std::exchange(o.owned_, false)),
      rank_(o.rank_),
      size_(o.size_) {}

Comm& Comm::operator=(Comm&& o) noexcept {
  if (this != &o) {
    reset();
    comm_ = std::exchange(o.comm_, MPI_COMM_NULL);
    owned_ = std::exchange(o.owned_, false);
    rank_ = o.rank_;
    size_ = o.size_;
  }
  return *this;
}

Comm::~Comm() { reset(); }

void Comm::reset() noexcept {
  if (owned_ && comm_ != MPI_COMM_NULL) {
    int finalized = 0;
    MPI_Finalized(&finalized);
    if (!finalized) MPI_Comm_free(&comm_);
  }
  comm_ = MPI_COMM_NULL;
  owned_ = false;
}

void Comm::query() {
  if (comm_ == MPI_COMM_NULL) return;
  MPI_Comm_rank(comm_, &rank_);
  MPI_Comm_size(comm_, &size_);
}

Comm Comm::split(int color, int key) const {
  Comm out;
  MPI_Comm_split(comm_, color, key, &out.comm_);
  out.owned_ = true;
  out.query();
  return out;
}

Comm Comm::dup() const {
  Comm out;
  MPI_Comm_dup(comm_, &out.comm_);
  out.owned_ = true;
  out.query();
  return out;
}

void Comm::barrier() const { MPI_Barrier(comm_); }

void Comm::bcast(std::string& s, int root) const {
  long n = static_cast<long>(s.size());
  bcast(n, root);
  s.resize(static_cast<std::size_t>(n));
  if (n > 0) MPI_Bcast(s.data(), static_cast<int>(n), MPI_CHAR, root, comm_);
}

}  // namespace wake3d::mpi
