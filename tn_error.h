#ifndef TN_ERROR_H
#define TN_ERROR_H

#include <atomic>
#include <cstdlib>

namespace tn {

struct fatal_error {
  int status;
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

[[noreturn]] inline void fatal(int status)
{
  if (get_error_mode() == error_mode::throw_exception) throw fatal_error{status};

  // Preserve the CLI's exit handlers and stdio flush without unwinding
  // automatic objects (including buffered output streams).
  std::exit(status);
}

} // namespace tn

#endif
