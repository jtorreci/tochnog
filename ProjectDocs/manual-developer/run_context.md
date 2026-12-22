# Run context shell (P3.1)

`run_context.h` and `run_context.cc` introduce `tn::RunContext`, an empty
placeholder for state moved in later P3 stages. No existing global state has
moved, and this stage does **not** make a second calculation safe.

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
The current process-lifetime worker pool and all other global state remain;
context ownership, pool teardown and a supported repeated-run API are future P3
work. The scope must outlive all work dispatched from it.

`tests/unit/run_context_test.cc` covers nesting, missing-context and guard
rejection diagnostics and statuses, guard release, dispatch with one and four
workers, context replacement, pool shrinking/reuse, and nested worker dispatch.
The factory orchestrator runs the clean build and byte-identical gates; these
tests alone do not prove output identity or reentrancy.
