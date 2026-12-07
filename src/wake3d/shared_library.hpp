/**
 * \file   shared_library.hpp
 * \brief  A dlopen'ed library, closed on destruction.
 */
#pragma once

#include <string>

namespace wake3d {

class SharedLibrary {
 public:
  SharedLibrary() = default;
  /** Opens \p path; throws wake3d::Error if it cannot be loaded. */
  explicit SharedLibrary(std::string path);
  ~SharedLibrary();
  SharedLibrary(SharedLibrary&& o) noexcept;
  SharedLibrary& operator=(SharedLibrary&& o) noexcept;
  SharedLibrary(const SharedLibrary&) = delete;
  SharedLibrary& operator=(const SharedLibrary&) = delete;

  bool loaded() const noexcept { return handle_ != nullptr; }
  const std::string& path() const noexcept { return path_; }
  /** "libdg4est3d.so" -> "dg4est3d" */
  const std::string& short_name() const noexcept { return name_; }

  /** The symbol, or nullptr if the library does not define it. */
  template <class Fn>
  Fn* optional(const char* symbol) const {
    return reinterpret_cast<Fn*>(lookup(symbol));
  }
  /** The symbol; throws wake3d::Error if the library does not define it. */
  template <class Fn>
  Fn* required(const char* symbol) const {
    return reinterpret_cast<Fn*>(lookup_required(symbol));
  }

 private:
  void* lookup(const char* symbol) const;
  void* lookup_required(const char* symbol) const;
  void close() noexcept;

  void* handle_ = nullptr;
  std::string path_;
  std::string name_;
};

}  // namespace wake3d
