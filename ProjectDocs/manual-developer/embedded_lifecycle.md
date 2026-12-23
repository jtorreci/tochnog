# Embedded lifecycle (P3.8)

`tn::run_main(int argc, char *argv[])`, declared in `tn_run.h` and implemented in
`tn_run.cc`, is the sequential in-process calculation entry. It uses the same
arguments, current working directory, console sink and output files as the CLI.
`main` in `tn.cc` only returns `run_main`'s status. The entry itself never calls
`exit`, `_exit` or `abort`.

Each call creates a fresh `tn::RunContext` and returns the status that the CLI
would return. Calls are serialized by `tn::RunGuard`; nested or concurrent
calculations remain unsupported. The previous `tn::error_mode` is restored when
the call returns.

## Former direct termination routes

| Former site | P3.8 route |
| --- | --- |
| `tn.cc`, body of `main` | Moved to `tn_run.cc`; the command-line boundary is only `return tn::run_main(argc, argv)`. |
| `miscel.cc`, `exit_tn()` ending in `exit(0)` | `tn::fatal(0)` throws in `run_main`'s internal throw mode. The boundary catches it and returns status zero after the final prints and `db_close()`. |
| `rotate3d.cc`, POSIX `execv` | `rotate3d_exec()` throws `tn::rotate3d_request` with copies of the executable and generated input names. `run_main` starts that input in a fresh context after complete 2D teardown. |
| `rotate3d.cc`, Windows `_spawnv` followed by `std::exit` | The same continuation request and fresh-context loop replace the spawned child; the 3D status becomes the `run_main` status. |
| `print_vt.cc`, two illegal-element `exit(TN_EXIT_STATUS)` branches | `vtk_error_stop()` records the partial file's on-disk size and throws `partial_file_error`. After stream unwinding, the boundary truncates only bytes added by unwinding, runs the normal error handler and returns the original status. Default non-embedded `tn::fatal` behavior still uses `std::exit`. |
| `hypo.c`, invalid-porosity `exit(1)` | `hypo_()` returns 1 after the two original messages. Both `hypoplas.cc` bridges check that return and call `tn::fatal(status)`, including from a worker; the pool propagates it and `run_main` returns 1. |

Other `tn::fatal(status)` sites already had a typed throw mode from P2.
`run_main` selects that mode internally, so their status reaches its boundary
instead of ending the process. The default `exit_process` mode remains for
legacy direct callers and their characterization tests.

## Error handlers and artifacts

The old glibc `on_exit(exit_gid_error_handler, ...)` registration is gone. A
direct nonzero fatal invokes the same handler once at the run boundary, while
the failed context is alive. `tn::fatal` records the legacy `parallel_active`
guard before worker teardown, so a direct worker fatal still skips the GiD
print as before. Non-glibc direct fatals do not gain a new print.

`exit_tn_on_error()` marks its throw with `database_snapshot`. Once worker
dispatch has joined, the boundary sets `parallel_active` to zero, prints the
legacy full database snapshot and the GiD error files, and flushes the console
sink. It does not invoke the general handler a second time. A target-check
failure in `exit_tn()` retains its existing no-GiD-error-file behavior.

The two VTK branches are special because the former `std::exit` deliberately
did not unwind their automatic `ofstream`. Exception unwinding would flush
additional buffered text. `partial_file_error` therefore carries the file name
and pre-unwind size; `std::filesystem::resize_file` restores exactly that
prefix before the error handler runs.

Before an error handler runs, `tn::release_caller_data_lock()` releases the
shared data mutex if the exception interrupted a legacy lock/unlock pair on
the calling thread. The backend-neutral inline `thread_local` in
`run_context.h` records the exact `RunContext` that acquired the lock, so a
nested `run_main` cannot unlock its fresh inner context instead of an outer
host context. Serial backends leave the pointer null and share the same
no-op release, which keeps their links independent of `sysposix.cc`. This
prevents both a self-deadlock in the handler and destruction of a locked
mutex. The per-attempt boundary guard repeats the idempotent cleanup on
normal returns, rotation and arbitrary C++ exceptions. Worker threads
already release their own interrupted lock during dispatch cleanup.

The forked tests pin idempotence and owner selection: the release
(`caller_lock_owner`) and the unlock path (`caller_lock_owner_unlock`) both
target the context that took the lock, never the context that happens to be
active. The boundary wiring
that destroys a context after an interrupted lock is pinned only under a
ThreadSanitizer (TSan) build: ordinary tests cannot portably observe the
undefined behavior of destroying a locked `std::mutex`, which is benign on
glibc. No TSan result is implied by the ordinary unit-suite result.

A host that takes the legacy data lock before a call does not get it back:
the boundary releases the recorded owner on every returning path, so the
host must not run its matching `parallel_sys_unlock()` after the call.

## Rotation evidence and continuation

Before P3.8, `exit_tn()` closed the 2D database and wrote the ready message.
`rotate3d_exec()` then wrote `<base>_rotate3d.dat` and
`<base>_rotate3d_mesh.dat` earlier in the rotation workflow, printed and logged
the continuation message, and re-executed `rotate3d_program` with
`<base>_rotate3d.dat`. On POSIX, `rotate3d_program_put()` preferred
`readlink("/proc/self/exe")` and fell back to `argv[0]`; successful `execv`
replaced the process. Windows waited for `_spawnv` and exited with its status.

The generated inputs and both continuation messages are unchanged. The request
now leaves the per-attempt function, destroying the 2D context first. Only then
does `run_main` invoke an argc=2 calculation with the copied program and data
names. The generated 3D calculation therefore has its own database, run state,
scope, guard and worker pool, and its status is the status returned to the CLI
or embedding caller.

One difference against the frozen C line is accepted by the owner
(`odd/factory/accepted-diffs.txt`): the C line ended a rotation stop with a
process exit that did not flush the stream that had written the generated 3D
input, so `mesh_rotate_force_error1_rotate3d.dat` and
`mesh_rotate_sweep_error1_rotate3d_mesh.dat` stayed empty. The C++ route
unwinds that stream, so both files now hold their content. Every other output
of the 2181 corpus inputs stays byte-identical.

## Teardown order

Normal status returns, `tn::fatal_error`, rotation requests and arbitrary C++
exceptions all use the same ownership order:

1. Release the calling thread's shared data lock if a legacy exception left
   it held.
2. Stop accepting worker work, wake and join every pool thread.
3. Destroy `WorkerState`, including its remaining integration-point arrays.
4. Destroy the remaining context members in reverse declaration/dependency
   order: solver, print, serial, initialization, input, then database.
5. Unwind `RunScope`, restoring the caller's previous active-context pointer.
6. Release `RunGuard`; restore the caller's error mode at the outer boundary.

`WorkerState` is the last `RunContext` member, so member destruction performs
steps 2-4 in that order. The per-attempt declarations in `tn_run.cc` put the
lock cleanup before the context and own the scope before the context, making
reverse local destruction perform steps 1-6 without a run-wide `reset()`.
No worker, caller-held data lock or active `RunScope` survives a return.
An arbitrary non-`fatal_error` exception is not converted into a fabricated
status: after this teardown it propagates to the C++ caller.

## What M19 may rely on

M19 may use sequential calls with a fresh calculation per call, including
failure followed by success and 2D-to-3D continuation. It may rely on the CLI
status, console bytes and result-file routes, caller-lock release, worker
join, context destruction and guard release. The production message path
(`pri()` and the final CPU-time line) flushes the run's console bytes before
`run_main` returns, so a host can capture them immediately. A binding must
still catch every C++ exception at any C ABI boundary.

This is not concurrent embedding. The current directory, console streams,
environment and optional MPI/PETSc initialization remain process resources;
`RunGuard` rejects overlapping runs. M19 still chooses its binding and result
API. The complete second-run contamination matrix is separate acceptance work;
this page describes the lifecycle mechanism, not a substitute for that matrix
or the frozen-output gate.
