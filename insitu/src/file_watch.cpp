#include "file_watch.hpp"

#include <algorithm>
#include <cstdint>
#include <fstream>
#include <sstream>
#include <system_error>

namespace wake3d::insitu {

FileWatch::FileWatch(MPI_Comm comm, std::filesystem::path file, std::chrono::milliseconds settle)
    : comm_(comm), file_(std::move(file)), settle_(settle) {
  MPI_Comm_rank(comm_, &rank_);
}

FileWatch::State FileWatch::poll(std::string& text) {
  namespace fs = std::filesystem;
  long long header[2] = {0, 0};  // state, text length
  if (rank_ == 0) {
    std::error_code ec;
    const auto t = fs::last_write_time(file_, ec);
    const auto size = ec ? 0 : fs::file_size(file_, ec);
    if (ec) {
      if (!missing_reported_) header[0] = static_cast<long long>(State::Missing);
      missing_reported_ = true;
    } else {
      missing_reported_ = false;
      const bool changed = !mtime_ || *mtime_ != t || size_ != size;
      // the first read is immediate (the file as the run starts); later
      // changes wait until the file is settle_ old (an editor may be writing)
      const bool settled = !mtime_ || fs::file_time_type::clock::now() - t >= settle_;
      if (changed && settled) {
        std::ifstream in(file_, std::ios::binary);
        std::ostringstream ss;
        ss << in.rdbuf();
        if (in || in.eof()) {
          text = ss.str();
          mtime_ = t;
          size_ = size;
          header[0] = static_cast<long long>(State::Changed);
          header[1] = static_cast<long long>(text.size());
        }
      }
    }
  }
  MPI_Bcast(header, 2, MPI_LONG_LONG, 0, comm_);
  const auto state = static_cast<State>(header[0]);
  if (state == State::Changed) {
    if (rank_ != 0) text.resize(static_cast<std::size_t>(header[1]));
    // broadcast in pieces below INT_MAX bytes
    std::size_t off = 0;
    while (off < text.size()) {
      const int n = static_cast<int>(std::min<std::size_t>(text.size() - off, 1u << 30));
      MPI_Bcast(text.data() + off, n, MPI_CHAR, 0, comm_);
      off += static_cast<std::size_t>(n);
    }
  }
  return state;
}

}  // namespace wake3d::insitu
