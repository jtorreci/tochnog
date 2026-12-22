#ifndef TN_WORKER_STATE_H
#define TN_WORKER_STATE_H

#include <mutex>

namespace tn {

unsigned long next_run_generation() noexcept;

// Per-run threading infrastructure and material state shared by workers.
// The pool implementation is private to the selected system backend.
struct WorkerState {
  struct Pool;
  Pool *pool = nullptr;
  std::mutex data_mutex;
  long int inext = 0;
  const unsigned long generation = next_run_generation();

  // Shared stress-recovery state (formerly globals in polynom.cc).
  long int stress_recovery_absolute_value = 1;
  long int stress_recovery_post_pass_value = 0;
  double *materi_ip_stress_values = nullptr;
  long int *materi_ip_stress_npoint_values = nullptr;
  long int materi_ip_stress_nelem_value = 0;

  ~WorkerState();
};

// Implemented by sysposix.cc and sysother.cc. Must be idempotent.
void stop_worker_pool(WorkerState &worker) noexcept;

// Invalidates thread-local value caches on both pool and calling threads.
template<typename T>
struct RunCache {
  unsigned long generation = 0;
  T value{};

  T &current(unsigned long run_generation)
  {
    if (generation != run_generation) {
      value = T{};
      generation = run_generation;
    }
    return value;
  }
};

} // namespace tn
#endif
