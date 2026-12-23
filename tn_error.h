#ifndef TN_ERROR_H
#define TN_ERROR_H

#include <atomic>
#include <cstdlib>
#include <string>
#include <utility>

namespace tn {

struct fatal_error {
  int status;
  bool parallel_active;
  bool database_snapshot;
};

struct partial_file_error {
  int status;
  std::string filename;
  unsigned long long size;
  bool parallel_active;
};

struct rotate3d_request {
  std::string program;
  std::string data_file;
};

enum class error_mode { exit_process, throw_exception };

namespace detail {
inline std::atomic<error_mode> fatal_mode{error_mode::exit_process};
}

// Set only between runs; a calculation is not reentrant.
inline void set_error_mode(error_mode mode) noexcept
{
  detail::fatal_mode.store(mode, std::memory_order_relaxed);
}

inline error_mode get_error_mode() noexcept
{
  return detail::fatal_mode.load(std::memory_order_relaxed);
}

// Snapshot the legacy handler guard before the dispatcher resets it.
bool fatal_parallel_active() noexcept;

[[noreturn]] inline void fatal(int status, bool database_snapshot=false)
{
  if (get_error_mode() == error_mode::throw_exception)
    throw fatal_error{status, fatal_parallel_active(), database_snapshot};

  // Preserve the CLI's exit handlers and stdio flush without unwinding
  // automatic objects (including buffered output streams).
  std::exit(status);
}

[[noreturn]] inline void fatal_partial_file(int status, std::string filename,
  unsigned long long size)
{
  if (get_error_mode() == error_mode::throw_exception)
    throw partial_file_error{status, std::move(filename), size,
      fatal_parallel_active()};

  std::exit(status);
}

} // namespace tn

#endif
