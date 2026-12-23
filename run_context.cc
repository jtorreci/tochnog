#include "run_context.h"
#include "tn_error.h"

#include <atomic>
#include <cstdio>

namespace tn {
namespace {
thread_local RunContext *active = nullptr;
std::atomic_flag run_in_progress = ATOMIC_FLAG_INIT;
std::atomic<unsigned long> run_generation{0};
}

unsigned long next_run_generation() noexcept
{
  return run_generation.fetch_add(1, std::memory_order_relaxed) + 1;
}

WorkerState::~WorkerState()
{
  stop_worker_pool(*this);
  delete[] materi_ip_stress_values;
  delete[] materi_ip_stress_npoint_values;
}

RunScope::RunScope(RunContext &context) noexcept : RunScope(&context) {}
RunScope::RunScope(RunContext *context) noexcept : previous_(active) { active = context; }
RunScope::~RunScope() { active = previous_; }

RunContext *active_run() noexcept { return active; }

bool fatal_parallel_active() noexcept
{
  return active!=nullptr && active->init.parallel_active!=0;
}

RunContext &current_run()
{
  if (!active) {
    std::fputs("Tochnog programming error: no active run context.\n", stderr);
    tn::fatal(1);
  }
  return *active;
}

void release_caller_data_lock() noexcept
{
  RunContext *const context = data_locked;
  if (!context) return;
  data_locked = nullptr;
  context->worker.data_mutex.unlock();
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
