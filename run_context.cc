#include "run_context.h"
#include "tn_error.h"

#include <atomic>
#include <cstdio>

namespace tn {
namespace {
thread_local RunContext *active = nullptr;
std::atomic_flag run_in_progress = ATOMIC_FLAG_INIT;
}

RunScope::RunScope(RunContext &context) noexcept : RunScope(&context) {}
RunScope::RunScope(RunContext *context) noexcept : previous_(active) { active = context; }
RunScope::~RunScope() { active = previous_; }

RunContext *active_run() noexcept { return active; }
RunContext &current_run()
{
  if (!active) {
    std::fputs("Tochnog programming error: no active run context.\n", stderr);
    tn::fatal(1);
  }
  return *active;
}

RunGuard::RunGuard()
{
  if (run_in_progress.test_and_set(std::memory_order_acquire)) {
    std::fputs("Tochnog error: concurrent in-process runs are unsupported.\n", stderr);
    tn::fatal(1);
  }
}
RunGuard::~RunGuard() { run_in_progress.clear(std::memory_order_release); }
} // namespace tn
