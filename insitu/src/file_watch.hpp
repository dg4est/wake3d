/**
 * \file   file_watch.hpp
 * \brief  Watches a text file for changes during the run. Only the root rank
 *         touches the file system; the text is broadcast when it changed.
 */
#pragma once
#include <mpi.h>

#include <chrono>
#include <filesystem>
#include <optional>
#include <string>

namespace wake3d::insitu {

class FileWatch {
 public:
  enum class State { Unchanged, Changed, Missing };

  /** \p settle: after the first read, a file modified more recently than
   *  this is not read yet (it may still be being written); it is read at a
   *  later poll. */
  FileWatch(MPI_Comm comm, std::filesystem::path file,
            std::chrono::milliseconds settle = std::chrono::milliseconds(1000));

  /** Collective. Changed: \p text holds the new contents. Missing: the file
   *  does not exist (reported once per disappearance). */
  State poll(std::string& text);

  const std::filesystem::path& path() const { return file_; }

 private:
  MPI_Comm comm_;
  int rank_ = 0;
  std::filesystem::path file_;
  std::chrono::milliseconds settle_;
  // root only: the version last read
  std::optional<std::filesystem::file_time_type> mtime_;
  std::uintmax_t size_ = 0;
  bool missing_reported_ = false;
};

}  // namespace wake3d::insitu
