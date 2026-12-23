# Fatal errors and worker threads

The command-line executable enters through `tn::run_main`, which selects
`tn::error_mode::throw_exception`, catches the typed run stops at its
boundary and returns their status to `main`. `tn::fatal(int status)` in
`tn_error.h` still calls `std::exit(status)` in the default
`exit_process` mode for legacy callers outside `run_main`. The embedded
boundary explicitly preserves stdio flushing, the GiD error handler and
partial output files, including those with unflushed local streams.

## Calling and catching

- Print diagnostics at the original call site. Call `tn::fatal` with the
  original status, even when that status is zero.
- `db_error()` in `database.cc` prints the record name and index before
  dispatch. `exit_tn_on_error()` in `miscel.cc` prints the routine and
  element context, then marks its `tn::fatal` with `database_snapshot`.
  After worker teardown, `run_main` writes the legacy database/GiD
  snapshots while the failed context is still alive.
- An in-process host calls `tn::run_main`; it does not need to select an
  error mode or catch `tn::fatal_error` for an ordinary calculation. The
  entry restores the caller's previous mode before returning. Diagnostics
  have already been written when the typed error reaches the boundary.
- Throw mode unwinds local streams. The two VTK stops therefore carry the
  pre-unwind file size in `tn::partial_file_error`, and the boundary
  restores that prefix before returning. This does not make the solver
  reentrant or guarantee that a failed calculation can be resumed.

## POSIX worker backend

`parallel_sys_routine()` in `sysposix.cc` dispatches once per worker in
`options_processors` (clamped to 1 through `MTHREAD`). The persistent pool
uses C++17 `std::thread`, `std::mutex` and `std::condition_variable`; loop
distribution and nested serial dispatch within a worker are unchanged.
The canonical build retains the system pthread link flag for standard
library implementations that need it (e.g. glibc before 2.34), not the
deleted repository shim.

In default `exit_process` mode a fatal worker calls `std::exit` itself.
In `run_main` throw mode the worker captures the exception and releases
its shared data lock if a legacy manual lock/unlock pair was interrupted.
The dispatching thread waits for all scheduled routines, stops and joins
the pool, and propagates the first captured exception. A later dispatch
can start new workers.

Pool storage belongs to the run context and is joined on every `run_main`
return. If a fatal escapes on the calling thread while that thread holds
the shared data lock, `tn::release_caller_data_lock()` releases it before
the error handler runs and before the context destroys its mutex. A
boundary guard performs the same idempotent cleanup for arbitrary C++
exceptions.

## Direct exit paths outside the dispatcher

| Path | Reason |
| --- | --- |
| `miscel.cc`, `exit_tn()` | `tn::fatal(0)` reaches the `run_main` boundary after results are written and the database is closed; the entry returns status zero. |
| `rotate3d.cc`, `rotate3d_exec()` | `tn::rotate3d_request` carries the generated input to a fresh-context continuation. The 3D status becomes the `run_main` status. |
| `print_vt.cc`, both illegal element type branches | `tn::partial_file_error` carries the pre-unwind size; the boundary restores the partial file, emits the GiD error output and returns the original status. |
| `hypo.c`, invalid porosity | `hypo_()` returns 1 and the `hypoplas.cc` bridge calls `tn::fatal(1)`, including through worker propagation. |

No direct process exit remains on a `run_main` calculation path. The
canonical build uses `sysposix.cc`; the legacy makefile can still select
`sysother.cc` and `syssgi.cc`, which are not part of this migration. See
[embedded_lifecycle](embedded_lifecycle.md) for the complete entry and
teardown contract.

## Regression checks

`tests/unit/error_path_test.cc` checks the default mode, no-unwind
termination with stdio flushing, exact status in throw mode (including
status zero), and a worker fatal in CLI mode. It also checks propagation
of a nested worker failure while holding the data mutex and pool reuse
after that failure. The validation suite checks an unknown
keyword, the existing `db_error` cases and the four-worker
`pool_nested_exit_error1` case. Compare the partial VTK file for
`quad6_interface_vtk_error1` as well as stdout and exit status.
`tests/unit/p3_lifecycle_test.cc` runs eleven forked embedded-lifecycle
cases, including repeated runs, each former direct exit, worker teardown,
arbitrary exceptions and a fatal while the calling thread holds the shared
data lock.
