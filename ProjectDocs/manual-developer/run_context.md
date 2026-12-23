# Run context shell (P3.1)

`run_context.h` and `run_context.cc` provide `tn::RunContext`. It owns the database, [input state](input_state.md),
[initialization state](init_state.md), serial/solver/print state and [worker state](worker_state.md). P3.3b connects
all 182 former `initia.cc` file-scope non-`thread_local` variables to `RunContext::init` through function-local
aliases. At that stage other global state still remained, so the shell alone did **not** make a second calculation safe; the P3.8 entry and teardown contract below closes that lifecycle.

`tn::RunScope` installs a context in thread-local storage, restoring the previous
pointer on destruction, including exception unwinding. `tn::current_run()`
returns the active context; without one it reports a programming error on
stderr and calls `tn::fatal(1)`. `active_run()` is the nullable dispatch
accessor, allowing the existing context-free worker tests and legacy callers to
continue to run. The pointer must not outlive its context.

Both accessors and the pointer itself (`tn::detail::active`, an `inline
thread_local`) are defined in `run_context.h`, so every call site compiles to
one thread-local load. Only the error report (`tn::detail::no_active_run()`)
stays out of line. Keep it that way: `current_run()` runs about 1.4 billion
times in `ho_mech1`. As an out-of-line call it made the C++ binary 7 % slower
on average than the C freeze, and up to 24 % slower on single models
(benchmark of 2026-12-23).

`tn::RunGuard` is acquired once at a top-level entry, not by workers or nested
scopes. Its atomic process-wide flag rejects a concurrent or nested top-level
run with an unsupported-concurrency diagnostic and `tn::fatal(1)`. In throw
mode destruction releases the flag; command-line `std::exit` intentionally
does not unwind it. Standard C++ atomics are the only external facilities used.

`tn::run_main` in `tn_run.cc` creates the guard, context and scope before
initializing each legacy run; `main` in `tn.cc` only returns its status.
`parallel_sys_routine` in `sysposix.cc` captures the dispatching thread's
pointer under the pool mutex and each participating worker installs it for
the callback, restoring its previous pointer before reporting completion.
Nested worker dispatch already runs inline. `sysother.cc` scopes its serial
callback; `syssgi.cc` passes the captured pointer through its fork callback.
P3.5 moved the canonical pool into `WorkerState`: it is created on first
dispatch, stopped and joined on normal or exceptional context destruction,
and destroyed before the database/cache/sink members. A failed throw-mode
dispatch also stops its pool and can create a fresh one on the next dispatch.

P3.8 makes the destruction order explicit. The boundary first releases the
calling thread's shared data lock when an interrupted legacy lock/unlock pair
left it held. `run_context.h` owns the backend-neutral inline `thread_local`
lock pointer and `run_context.cc` releases the exact context recorded by
`parallel_sys_lock`, even when a nested run installed another active context.
`parallel_sys_unlock` releases that same recorded owner, not the mutex of the
context that happens to be active.
Consequently `sysother` and other serial backends need no duplicate release
definition. The per-attempt local declarations own the scope before the
context, so reverse destruction stops and joins the pool through the context's
last member (`WorkerState`), destroys the solver, print, serial, input and
database members, and only then unwinds `RunScope`. `RunGuard` is released
last. This order holds for normal status returns, `tn::fatal_error`, rotation
requests and arbitrary exception unwinding. A new call constructs a complete
fresh context; no run reset, caller-held data lock or surviving worker is
used. Calls remain serialized and a nested `RunGuard` is still rejected.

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

`run_main` selects throw mode for the duration of the call and restores the
caller's mode on return. It does not register a process exit handler. On a
direct nonzero `fatal_error`, the glibc GiD handler runs once at the boundary
while the failed run's context is still alive; the handler's original parallel
guard is captured when `tn::fatal` throws, before pool teardown resets it.
`exit_tn_on_error` marks its fatal so the boundary prints the legacy database
and GiD snapshots after worker join. Normal `exit_tn()` returns status zero
through the same typed-stop route. `partial_file_error` restores the on-disk
size of a partial VTK file after stream unwinding, preserving the bytes that
the former direct `std::exit` left behind. Non-glibc direct fatals do not gain
a GiD handler. Arbitrary C++ exceptions are not translated: they unwind the
same ordered context/scope teardown and propagate to the caller.

`rotate3d_exec` throws a continuation request containing copies of the program
and generated input names. `run_main` handles it only after the 2D guard,
context and scope have been destroyed, then performs a fresh argc=2 run and
returns that run's status. Thus `control_mesh_rotate` no longer needs `execv`,
`_spawnv` or a surviving 2D context.
