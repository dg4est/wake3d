#include "wake3d/shared_library.hpp"

#include <dlfcn.h>

#include <utility>

#include "wake3d/log.hpp"

namespace wake3d {
namespace {

std::string library_name(const std::string& path) {
  const auto slash = path.find_last_of('/');
  std::string base = (slash == std::string::npos) ? path : path.substr(slash + 1);
  if (base.rfind("lib", 0) == 0) base.erase(0, 3);
  if (const auto so = base.rfind(".so"); so != std::string::npos && so > 0) base.erase(so);
  return base;
}

}  // namespace

SharedLibrary::SharedLibrary(std::string path) : path_(std::move(path)), name_(library_name(path_)) {
  handle_ = dlopen(path_.c_str(), RTLD_LAZY | RTLD_LOCAL);
  if (!handle_) {
    const char* err = dlerror();
    throw Error("cannot load " + path_ + ": " + (err ? err : "unknown error"));
  }
}

SharedLibrary::~SharedLibrary() { close(); }

SharedLibrary::SharedLibrary(SharedLibrary&& o) noexcept
    : handle_(std::exchange(o.handle_, nullptr)), path_(std::move(o.path_)), name_(std::move(o.name_)) {}

SharedLibrary& SharedLibrary::operator=(SharedLibrary&& o) noexcept {
  if (this != &o) {
    close();
    handle_ = std::exchange(o.handle_, nullptr);
    path_ = std::move(o.path_);
    name_ = std::move(o.name_);
  }
  return *this;
}

void SharedLibrary::close() noexcept {
  if (handle_) dlclose(handle_);
  handle_ = nullptr;
}

void* SharedLibrary::lookup(const char* symbol) const {
  if (!handle_) return nullptr;
  dlerror();
  return dlsym(handle_, symbol);
}

void* SharedLibrary::lookup_required(const char* symbol) const {
  void* p = lookup(symbol);
  if (!p) throw Error(path_ + " does not define " + symbol);
  return p;
}

}  // namespace wake3d
