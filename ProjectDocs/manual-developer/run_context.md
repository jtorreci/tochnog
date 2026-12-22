# Run context shell (P3.1)

`run_context.h` and `run_context.cc` provide `tn::RunContext`. It owns the database, [input state](input_state.md),
[initialization state](init_state.md), serial/solver/print state and [worker state](worker_state.md). P3.3b connects
all 182 former `initia.cc` file-scope non-`thread_local` variables to `RunContext::init` through function-local
aliases; other global state still remains, so this does **not** make a second calculation safe.

`tn::RunScope` installs a context in thread-local storage, restoring the previous
pointer on destruction, including exception unwinding. `tn::current_run()`
returns the active context; without one it reports a programming error on
stderr and calls `tn::fatal(1)`. `active_run()` is the nullable dispatch
accessor, allowing the existing context-free worker tests and legacy callers to
continue to run. The pointer must not outlive its context.

`tn::RunGuard` is acquired once at a top-level entry, not by workers or nested
scopes. Its atomic process-wide flag rejects a concurrent or nested top-level
run with an unsupported-concurrency diagnostic and `tn::fatal(1)`. In throw
mode destruction releases the flag; command-line `std::exit` intentionally
does not unwind it. Standard C++ atomics are the only external facilities used.

`main` in `tn.cc` creates the guard, context and scope before initializing the
legacy run. `parallel_sys_routine` in `sysposix.cc` captures the dispatching
thread's pointer under the pool mutex and each participating worker installs it
for the callback, restoring its previous pointer before reporting completion.
Nested worker dispatch already runs inline. `sysother.cc` scopes its serial
callback; `syssgi.cc` passes the captured pointer through its fork callback.
P3.5 moved the canonical pool into `WorkerState`: it is created on first
dispatch, stopped and joined on normal or exceptional context destruction,
and destroyed before the database/cache/sink members. A failed throw-mode
dispatch also stops its pool and can create a fresh one on the next dispatch.
Default CLI `std::exit` behavior is unchanged. A supported repeated-run API
and the remaining global state are future P3 work. The scope must outlive all
work dispatched from it.

`tests/unit/run_context_test.cc` covers nesting, missing-context and guard
rejection diagnostics and statuses, guard release, dispatch with one and four
workers, context replacement, pool shrinking/reuse, and nested worker dispatch.
`tests/unit/worker_state_test.cc` adds per-run defaults and independence,
thread-exit evidence for pool join, generation-based cache invalidation,
exceptional teardown and failure-then-success. The factory orchestrator runs
the clean build and byte-identical gates; these tests alone do not prove
output identity or reentrancy.

## Database and exit-handler lifetime

`database.cc` and `initia.cc` formerly bound database members at file scope, before `main` could install a scope. Those bindings are now function-local. `tn::current_database()` resolves `current_run().database`; no fallback process database exists. The record schema remains shared.

In `tn.cc`, `main` constructs the guard, context and scope before `initialize()` and registers `exit_gid_error_handler` with `on_exit` on glibc. `tn_error.h` defaults to `exit_process`, and no production caller changes that mode: `tn::fatal()` uses `std::exit`, which does not unwind the automatic context or scope before exit handlers execute. The normal `exit_tn()` path also exits directly with status zero. Thus the CLI fatal path does not reach `main`'s `catch (tn::fatal_error)` in its default mode. On an error, the handler in `miscel.cc` may read the database when its readiness and parallel guards permit it.

In opt-in throw mode, a `fatal_error` can reach that catch after `RunScope` and `RunContext` have been destroyed. A subsequent nonzero return from `main` can run the registered glibc handler with no active context; this remains a lifetime hazard for embedded/throw-mode use, not a supported lifecycle. P3.8 must address handler registration and teardown without changing CLI exit behavior. No claim is made that arbitrary C++ exceptions are caught there.
