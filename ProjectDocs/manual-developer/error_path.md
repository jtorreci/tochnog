# Fatal errors and worker threads

The command-line executable still terminates without unwinding automatic
objects. `tn::fatal(int status)` in `tn_error.h` calls `std::exit(status)`
by default. This preserves stdio flushing, the glibc `on_exit` GiD handler,
and partial output files, including those with unflushed local streams.

## Calling and catching

- Print diagnostics at the original call site. Call `tn::fatal` with the
  original status, even when that status is zero.
- `db_error()` in `database.cc` prints the record name and index before
  dispatch. `exit_tn_on_error()` in `miscel.cc` prints the routine and
  element context and retains its CLI database/GiD snapshots.
- A future in-process host can select
  `tn::set_error_mode(tn::error_mode::throw_exception)` before starting a
  calculation and catch `const tn::fatal_error &` at its boundary. The type
  carries just an `int status`: the diagnostics have already been written.
  `main()` in `tn.cc` leaves the default mode alone and returns the status
  if the exception reaches it.
- Throw mode unwinds local streams, and `exit_tn_on_error()` skips its
  terminating snapshots in that mode rather than changing the database
  while other workers can still be active. It is not a CLI option, does
  not promise identical partial files, and does not make the solver
  reentrant or guarantee that a failed calculation can be resumed.

## POSIX worker backend

`parallel_sys_routine()` in `sysposix.cc` dispatches once per worker in
`options_processors` (clamped to 1 through `MTHREAD`). The persistent pool
uses C++17 `std::thread`, `std::mutex` and `std::condition_variable`; loop
distribution and nested serial dispatch within a worker are unchanged.
The canonical build retains the system pthread link flag for standard
library implementations that need it (e.g. glibc before 2.34), not the
deleted repository shim.

In CLI mode the fatal worker calls `std::exit` itself. Pool storage lives
for the process, so exit does not try to destroy or join active workers.
In throw mode the worker captures the exception and releases its shared
data lock if a legacy manual lock/unlock pair was interrupted. The
dispatching thread waits for all scheduled routines, stops and joins the
pool, and propagates the first captured exception. A later dispatch can
start new workers. Pool cleanup after a successful embedding run belongs
to the future run-context lifecycle.

## Direct exit paths outside the dispatcher

| Path | Reason |
| --- | --- |
| `miscel.cc`, `exit_tn()` | Legacy successful calculation termination after results are written and the database is closed. Returning from this helper would let existing callers continue. |
| `rotate3d.cc`, `rotate3d_exec()` | The Windows 3D continuation terminates successfully with the spawned calculation's status; failures route through `tn::fatal`. On POSIX a successful `execv` replaces the process. |
| `print_vt.cc`, both illegal element type branches | Intentionally untouched by the round-2 decision. The fatal VTK regression depends on leaving its partial stream unflushed; these branches still exit even in throw mode. |
| `hypo.c`, invalid porosity | Legacy C material code outside the C++ port unit. It still exits even in throw mode. |

The canonical build uses `sysposix.cc`. The legacy makefile can still
select `sysother.cc` and `syssgi.cc`; they are not part of this migration.
Before exposing an in-process API, take ownership of calculation cleanup
and address the direct termination paths listed above.

## Regression checks

`tests/unit/error_path_test.cc` checks the default mode, no-unwind
termination with stdio flushing, exact status in throw mode (including
status zero), and a worker fatal in CLI mode. It also checks propagation
of a nested worker failure while holding the data mutex and pool reuse
after that failure. The validation suite checks an unknown
keyword, the existing `db_error` cases and the four-worker
`pool_nested_exit_error1` case. Compare the partial VTK file for
`quad6_interface_vtk_error1` as well as stdout and exit status.
