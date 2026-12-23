#ifndef TN_RUN_CONTEXT_H
#define TN_RUN_CONTEXT_H

#include "db_storage.h"
#include "input_state.h"
#include "init_state.h"
#include "serial_state.h"
#include "print_state.h"
#include "solver_state.h"
#include "worker_state.h"

namespace tn {

// P3.1 shell: the existing run globals have not moved here yet.
struct RunContext {
  Database database;
  InputState input;
  InitState init;
  SerialState serial;
  PrintState print;
  SolverState solver;
  WorkerState worker;
};

// Installs a context only on this thread; nested scopes restore their caller.
class RunScope {
public:
  explicit RunScope(RunContext &context) noexcept;
  explicit RunScope(RunContext *context) noexcept;
  ~RunScope();
  RunScope(const RunScope &) = delete;
  RunScope &operator=(const RunScope &) = delete;
private:
  RunContext *previous_;
};

namespace detail {
// The context installed on this thread. Defined inline in the header so that
// current_run() compiles to one thread-local load at every call site: it is
// called about a billion times per heavy model, and an out-of-line call cost
// 7-15 % of the run time against the C globals it replaced.
inline thread_local RunContext *active = nullptr;
// Cold path of current_run(): reports the missing context and calls tn::fatal.
void no_active_run();
}

inline RunContext *active_run() noexcept { return detail::active; }

inline RunContext &current_run()
{
  RunContext *const run = detail::active;
  if (__builtin_expect(run==nullptr, 0)) detail::no_active_run();
  return *detail::active;
}

// Context whose legacy shared-data mutex is locked by this thread, or null.
// The pointer also records ownership while a nested run changes active_run().
inline thread_local RunContext *data_locked = nullptr;

// Releases a legacy shared-data lock interrupted by an exception on this
// thread. Safe to call when this thread does not hold the lock.
void release_caller_data_lock() noexcept;

// One guard per top-level calculation, never one per worker or nested scope.
class RunGuard {
public:
  RunGuard();
  ~RunGuard();
  RunGuard(const RunGuard &) = delete;
  RunGuard &operator=(const RunGuard &) = delete;
};

} // namespace tn
#endif
