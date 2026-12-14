/**
 * \file   insitu.cpp
 * \brief  The C interface of libwake3d_insitu (see wake3d_insitu.h).
 */
#include <ascent.hpp>
#include <mpi.h>

#include <chrono>
#include <cstdarg>
#include <cstdio>
#include <filesystem>
#include <map>
#include <memory>
#include <optional>
#include <string>
#include <system_error>
#include <vector>

#include "actions.hpp"
#include "blueprint_mesh.hpp"
#include "file_watch.hpp"
#include "settings.hpp"
#include "wake3d_insitu.h"

namespace fs = std::filesystem;

namespace wake3d::insitu {
namespace {

std::string trim_message(std::string m) {
  while (!m.empty() && (m.front() == '\n' || m.front() == ' ')) m.erase(m.begin());
  while (!m.empty() && (m.back() == '\n' || m.back() == ' ')) m.pop_back();
  for (auto& c : m) {
    if (c == '\n') c = ' ';
  }
  return m;
}

class Library {
 public:
  Library(MPI_Comm comm, const char* input_file) {
    MPI_Comm_dup(comm, &comm_);
    MPI_Comm_rank(comm_, &rank_);
    input_ = fs::absolute(input_file && *input_file ? input_file : "input.insitu").lexically_normal();
    base_ = input_.parent_path();
    watch_ = std::make_unique<FileWatch>(comm_, input_);

    conduit::Node opts;
    opts["mpi_comm"] = MPI_Comm_c2f(comm_);
    opts["exceptions"] = "forward";
    opts["default_dir"] = base_.string();
    ascent_.open(opts);
    info("[insitu] Ascent in-situ visualization; settings: %s (re-read when it changes)", input_.c_str());
  }

  ~Library() {
    try {
      ascent_.close();
    } catch (...) {
    }
    action_watch_.clear();
    watch_.reset();
    MPI_Comm_free(&comm_);
  }

  void set_mesh(const wake3d_insitu_mesh& m) {
    mesh_.set_mesh(m);
    int nf = m.nfield;
    MPI_Allreduce(&m.nfield, &nf, 1, MPI_INT, MPI_MIN, comm_);
    if (nfield_ != nf) {  // reparse with the fields every rank has
      nfield_ = nf;
      parse_pending_ = !text_.empty();
    }
  }

  void execute(int step, bool final_step) {
    if (!mesh_.has_mesh()) return;
    poll_input();
    if (!settings_) return;
    poll_actions();

    std::vector<const Geometry*> due;
    for (const auto& g : settings_->geometries) {
      if (g.due(step, final_step)) due.push_back(&g);
    }
    if (due.empty()) return;

    using Clock = std::chrono::steady_clock;
    const auto t0 = Clock::now();
    auto mark = t0;
    std::vector<double> seconds;  // of every part, then of the whole step
    auto lap = [&] {
      const auto now = Clock::now();
      seconds.push_back(std::chrono::duration<double>(now - mark).count());
      mark = now;
    };
    const fs::path output = base_ / settings_->output_directory;
    if (rank_ == 0) {
      for (const Geometry* g : due) {
        std::error_code ec;
        fs::create_directories(geometry_directory(output, *g), ec);
        if (ec) warn("[insitu] cannot create %s: %s", geometry_directory(output, *g).c_str(), ec.message().c_str());
      }
    }
    const auto fields = published_fields(*settings_, due);
    conduit::Node data;
    if (mesh_.build(data, *settings_, fields, step, rank_) == 0) data.reset();  // nothing to show here
    ascent_.publish(data);
    lap();
    std::vector<std::string> parts{"mesh data"};

    // one execute per geometry: a geometry that fails (or finds nothing, like
    // a contour value outside the field's range) does not stop the others
    bool shown = false;
    for (const Geometry* g : due) {
      conduit::Node actions;
      build_actions(actions, {g}, output, mesh_.mesh().dim, user_actions_);
      if (actions.number_of_children() == 0) continue;
      std::string failure;
      try {
        ascent_.execute(actions);
      } catch (const conduit::Error& e) {
        failure = e.message();
      } catch (const std::exception& e) {
        failure = e.what();
      }
      lap();
      if (failure.empty()) {
        parts.push_back(g->label);
        shown = true;
      } else if (failure.find("resulted in no data") != std::string::npos) {
        parts.push_back(g->label + " (empty)");
        shown = true;
      } else {
        parts.push_back(g->label + " (failed)");
        const auto m = failure.find("message:");
        warn("[insitu] step %d: geometry %s failed: %s", step, g->label.c_str(),
             trim_message(m == std::string::npos ? failure : failure.substr(m + 8)).c_str());
      }
    }

    // the slowest rank's times: of every part, of the step, and the mean step so far
    seconds.push_back(std::chrono::duration<double>(Clock::now() - t0).count());
    MPI_Allreduce(MPI_IN_PLACE, seconds.data(), static_cast<int>(seconds.size()), MPI_DOUBLE, MPI_MAX, comm_);
    total_seconds_ += seconds.back();
    ++executions_;
    if (!shown) return;
    std::string line;
    for (size_t i = 0; i < parts.size(); ++i) {
      char t[32];
      std::snprintf(t, sizeof(t), " %.3f", seconds[i]);
      line += (i ? ", " : "") + parts[i] + t;
    }
    info("[insitu] step %d: %s; total %.3f sec (mean %.3f over %ld)", step, line.c_str(), seconds.back(),
         total_seconds_ / static_cast<double>(executions_), executions_);
  }

  void info(const char* fmt, ...) const __attribute__((format(printf, 2, 3))) {
    if (rank_ != 0) return;
    va_list ap;
    va_start(ap, fmt);
    std::vfprintf(stdout, fmt, ap);
    va_end(ap);
    std::fputc('\n', stdout);
    std::fflush(stdout);
  }
  void warn(const char* fmt, ...) const __attribute__((format(printf, 2, 3))) {
    if (rank_ != 0) return;
    va_list ap;
    va_start(ap, fmt);
    std::fputs("\x1B[1;33m", stdout);
    std::vfprintf(stdout, fmt, ap);
    std::fputs("\x1B[0m\n", stdout);
    va_end(ap);
    std::fflush(stdout);
  }
  int rank() const { return rank_; }

 private:
  void poll_input() {
    std::string text;
    switch (watch_->poll(text)) {
      case FileWatch::State::Changed:
        text_ = std::move(text);
        parse_pending_ = true;
        break;
      case FileWatch::State::Missing:
        if (settings_) warn("[insitu] %s is gone: keeping the current settings", input_.c_str());
        else warn("[insitu] %s not found: no visualization until it is created", input_.c_str());
        break;
      case FileWatch::State::Unchanged:
        break;
    }
    if (!parse_pending_) return;
    parse_pending_ = false;
    auto r = parse_settings(text_, mesh_.mesh().dim, nfield_);
    for (const auto& w : r.warnings) warn("[insitu] %s: %s", input_.filename().c_str(), w.c_str());
    if (!r.settings) {
      warn("[insitu] %s has errors; %s:", input_.c_str(),
           settings_ ? "keeping the previous settings" : "no visualization until they are fixed");
      for (const auto& e : r.errors) warn("[insitu]   %s", e.c_str());
      return;
    }
    settings_ = std::move(r.settings);
    describe();
  }

  /** Actions files of "actions" geometries, re-read when they change. */
  void poll_actions() {
    std::map<std::string, std::unique_ptr<FileWatch>> watch;
    std::map<std::string, conduit::Node> user;
    for (const auto& g : settings_->geometries) {
      if (g.type != GeometryType::Actions) continue;
      const fs::path file = fs::absolute(base_ / g.file).lexically_normal();
      auto it = action_watch_.find(g.label);
      if (it != action_watch_.end() && it->second->path() == file) {
        watch[g.label] = std::move(it->second);
        if (auto u = user_actions_.find(g.label); u != user_actions_.end()) user[g.label] = std::move(u->second);
      } else {
        watch[g.label] = std::make_unique<FileWatch>(comm_, file);
      }
      std::string text;
      const auto state = watch[g.label]->poll(text);
      if (state == FileWatch::State::Missing) warn("[insitu] %s (geometry %s) not found", file.c_str(), g.label.c_str());
      if (state != FileWatch::State::Changed) continue;
      conduit::Node n;
      try {
        const auto ext = file.extension().string();
        n.parse(text, ext == ".json" ? "json" : "yaml");
        if (!n.dtype().is_list()) throw std::runtime_error("expected a list of Ascent actions");
        user[g.label] = std::move(n);
        info("[insitu] %s: %d Ascent action(s) for geometry %s", file.c_str(),
             static_cast<int>(user[g.label].number_of_children()), g.label.c_str());
      } catch (const conduit::Error& e) {
        warn("[insitu] %s has errors (%s); %s", file.c_str(), e.message().c_str(),
             user.count(g.label) ? "keeping the previous actions" : "geometry skipped until fixed");
      } catch (const std::exception& e) {
        warn("[insitu] %s has errors (%s); %s", file.c_str(), e.what(),
             user.count(g.label) ? "keeping the previous actions" : "geometry skipped until fixed");
      }
    }
    action_watch_ = std::move(watch);
    user_actions_ = std::move(user);
  }

  void describe() const {
    const auto& s = *settings_;
    info("[insitu] %s: %zu geometr%s, output in %s", input_.filename().c_str(), s.geometries.size(),
         s.geometries.size() == 1 ? "y" : "ies", (base_ / s.output_directory).c_str());
    for (const auto& g : s.geometries) {
      std::string when = g.frequency > 0   ? "every " + std::to_string(g.frequency) + " steps"
                         : g.frequency < 0 ? "last step"
                                           : "off";
      std::string out = g.type == GeometryType::Actions ? g.file
                        : g.extract && g.image          ? "extract + image"
                        : g.image                       ? "image"
                                                        : "extract";
      info("[insitu]   %-16s %-10s %-18s %s", g.label.c_str(), geometry_name(g.type), when.c_str(), out.c_str());
    }
  }

  MPI_Comm comm_ = MPI_COMM_NULL;
  int rank_ = 0;
  fs::path input_, base_;
  std::unique_ptr<FileWatch> watch_;
  std::string text_;
  bool parse_pending_ = false;
  int nfield_ = 0;
  std::optional<Settings> settings_;
  std::map<std::string, std::unique_ptr<FileWatch>> action_watch_;
  std::map<std::string, conduit::Node> user_actions_;
  BlueprintMesh mesh_;
  double total_seconds_ = 0.0;  ///< of all executions (slowest rank of each)
  long executions_ = 0;
  ascent::Ascent ascent_;
};

std::unique_ptr<Library> g_lib;

void report(const char* what, const std::string& message) {
  int rank = 0;
  MPI_Comm_rank(MPI_COMM_WORLD, &rank);
  std::fprintf(stdout, "\x1B[1;31m[insitu] ERROR rank %d in %s: %s\x1B[0m\n", rank, what, message.c_str());
  std::fflush(stdout);
}

template <class F>
int guarded(const char* what, F&& f) {
  try {
    f();
    return 0;
  } catch (const conduit::Error& e) {  // Ascent and Conduit errors
    report(what, e.message());
  } catch (const std::exception& e) {
    report(what, e.what());
  } catch (...) {
    std::fprintf(stdout, "[insitu] ERROR in %s\n", what);
  }
  return 1;
}

}  // namespace
}  // namespace wake3d::insitu

using wake3d::insitu::g_lib;
using wake3d::insitu::guarded;
using wake3d::insitu::Library;

extern "C" {

int wake3d_insitu_abi_version(void) { return WAKE3D_INSITU_ABI_VERSION; }

int wake3d_insitu_initialize(int fortran_comm, const char* input_file) {
  return guarded("initialize", [&] { g_lib = std::make_unique<Library>(MPI_Comm_f2c(fortran_comm), input_file); });
}

int wake3d_insitu_set_mesh(const wake3d_insitu_mesh* mesh) {
  if (!g_lib || !mesh) return 1;
  return guarded("set_mesh", [&] { g_lib->set_mesh(*mesh); });
}

int wake3d_insitu_execute(int step, int final_step) {
  if (!g_lib) return 1;
  return guarded("execute", [&] { g_lib->execute(step, final_step != 0); });
}

void wake3d_insitu_finalize(void) {
  guarded("finalize", [] { g_lib.reset(); });
}

}  // extern "C"
