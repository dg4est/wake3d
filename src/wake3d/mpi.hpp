/**
 * \file   mpi.hpp
 * \brief  RAII wrappers over MPI: the environment, owning communicators, and
 *         typed collective helpers.
 */
#pragma once

#include <mpi.h>

#include <cstdint>
#include <span>
#include <string>
#include <type_traits>
#include <vector>

namespace wake3d::mpi {

/** Initializes MPI on construction and finalizes it on destruction. */
class Environment {
 public:
  Environment(int& argc, char**& argv);
  ~Environment();
  Environment(const Environment&) = delete;
  Environment& operator=(const Environment&) = delete;
};

template <class T>
MPI_Datatype datatype() {
  if constexpr (std::is_same_v<T, double>) return MPI_DOUBLE;
  else if constexpr (std::is_same_v<T, int>) return MPI_INT;
  else if constexpr (std::is_same_v<T, long>) return MPI_LONG;
  else if constexpr (std::is_same_v<T, char>) return MPI_CHAR;
  else if constexpr (std::is_same_v<T, unsigned char>) return MPI_UNSIGNED_CHAR;
  else if constexpr (std::is_same_v<T, std::int64_t>) return MPI_INT64_T;
  else static_assert(sizeof(T) == 0, "unsupported MPI datatype");
}

/** A communicator. Communicators this object created (split, dup) are freed
 *  on destruction; a wrapped one (world) is not. Move-only. */
class Comm {
 public:
  Comm() = default;
  static Comm world();
  /** Wraps a communicator without taking ownership. */
  static Comm wrap(MPI_Comm c);

  Comm(Comm&& o) noexcept;
  Comm& operator=(Comm&& o) noexcept;
  Comm(const Comm&) = delete;
  Comm& operator=(const Comm&) = delete;
  ~Comm();

  Comm split(int color, int key) const;
  Comm dup() const;

  MPI_Comm get() const noexcept { return comm_; }
  int rank() const noexcept { return rank_; }
  int size() const noexcept { return size_; }
  bool is_root() const noexcept { return rank_ == 0; }

  void barrier() const;

  template <class T>
  T allreduce(T value, MPI_Op op) const {
    T out{};
    MPI_Allreduce(&value, &out, 1, datatype<T>(), op, comm_);
    return out;
  }
  template <class T> T max(T v) const { return allreduce(v, MPI_MAX); }
  template <class T> T min(T v) const { return allreduce(v, MPI_MIN); }
  template <class T> T sum(T v) const { return allreduce(v, MPI_SUM); }
  /** Max over the communicator, defined on the root only. */
  template <class T>
  T reduce_max_to_root(T value) const {
    T out{};
    MPI_Reduce(&value, &out, 1, datatype<T>(), MPI_MAX, 0, comm_);
    return out;
  }
  bool any(bool v) const { return max(v ? 1 : 0) != 0; }
  bool all(bool v) const { return min(v ? 1 : 0) != 0; }

  template <class T>
  void bcast(T& value, int root = 0) const {
    MPI_Bcast(&value, 1, datatype<T>(), root, comm_);
  }
  void bcast(std::string& s, int root = 0) const;

  /** One value from every rank, in rank order. */
  template <class T>
  std::vector<T> allgather(T value) const {
    std::vector<T> out(static_cast<std::size_t>(size_));
    MPI_Allgather(&value, 1, datatype<T>(), out.data(), 1, datatype<T>(), comm_);
    return out;
  }

  /** Concatenates every rank's span in rank order. */
  template <class T>
  std::vector<T> allgatherv(std::span<const T> local) const {
    const auto counts = allgather(static_cast<int>(local.size()));
    std::vector<int> displs(counts.size(), 0);
    std::size_t total = 0;
    for (std::size_t i = 0; i < counts.size(); ++i) {
      displs[i] = static_cast<int>(total);
      total += static_cast<std::size_t>(counts[i]);
    }
    std::vector<T> out(total);
    MPI_Allgatherv(local.data(), static_cast<int>(local.size()), datatype<T>(), out.data(),
                   counts.data(), displs.data(), datatype<T>(), comm_);
    return out;
  }

 private:
  void reset() noexcept;
  void query();

  MPI_Comm comm_ = MPI_COMM_NULL;
  bool owned_ = false;
  int rank_ = 0;
  int size_ = 0;
};

/** Wall-clock seconds. */
inline double wtime() { return MPI_Wtime(); }

}  // namespace wake3d::mpi
