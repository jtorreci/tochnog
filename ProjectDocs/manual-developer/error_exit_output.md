# error_exit_output (developer)

## Where

`miscel.cc` `exit_tn_on_error()`: prints the routine / node / element
stacks, then calls `tn::fatal(TN_EXIT_STATUS, true)`. In `tn::run_main`
the boundary stops and joins the workers, releases a caller-held data
lock, and then calls `print_database( -1, VERSION_NORMAL, -EVERYTHING )`
and `exit_gid_error_print()` while the failed context is alive. It returns
`TN_EXIT_STATUS` to `main` or the embedding caller.

## C197 (2026-12-15)

`print_gid_6()` copies the database into `VERSION_PRINT` and calls
`renumbering()` (`renumber.cc`), which reads `NODE_START_REFINED` (and,
with unknowns, `NODE_DOF` / `NODE_DOF_START_REFINED`) of every active
node with `db_dbl`. These records are created in the initialisation; an
input check that calls `exit_tn_on_error()` before it (for example
`check_elasti_poisson()`, `check.cc`, called from `input.cc`) made the
GiD print stop in `db_error()` with "Error detected for data item :
node_start_refined / record : 1".

`exit_gid_geometry_ready()` (static, `miscel.cc`) returns true when every
active `NODE` has `NODE_START_REFINED` and, when `nuknwn>0`, `NODE_DOF`
and `NODE_DOF_START_REFINED`; `exit_gid_error_print()` calls `print_gid()`
only then. The database print is unchanged. It returns a `bool`: the
Tochnog `YES` / `NO` are enum values and both are non-zero, so `NO`
cannot be used as a false condition.

Verification: `elasti_poisson_illegal1` / `_illegal2` (`NOT_EXPECTED`
marker of `expected_error_ok`, see
[build_safe_suite](build_safe_suite.md)); old/new binary comparison on
the 111 expected-error inputs of the suite: only these two changed (the
other differences are the thread order of error lines, which also
differs between two runs of the same binary).

## ERROR-EXIT-PRINT (2026-12-19)

The GiD print of an error stop follows the Professional 02-08-2026:
`<name>_error_flavia.msh` / `.res`, written fresh.

- `exit_gid_error_print()` (`miscel.cc`): skipped when it already ran
  (`print_gid_error_file`, also the guard against a second error inside
  the print), before `db_initialize()` (`tn::PrintState::print_gid_error_db_ready`, set in
  `input()`; an error in the initialisation part, for example
  `mrange_error3`, would read an unset database), inside a parallel loop
  (`parallel_active`) or without nodes. It sets `print_gid_error_file`, completes the start geometry
  when missing (`exit_gid_geometry_fill()`: `NODE_START_REFINED` from
  `NODE`, `NODE_DOF` / `NODE_DOF_START_REFINED` 0, only missing records;
  as the Professional prints an input check: input coordinates, dofs 0)
  and calls `print_gid( -YES, -1 )`.
- `print_gid_6()` (`print_g6.cc`): with `print_gid_error_file` the file
  base is `<name>_error` with `_flavia.msh` / `_flavia.res`, the mesh is
  written (`first_time_gid`) and the `control_print_gid_time` skip does
  not apply.
- Callers: the `run_main` boundary handles both the database-snapshot stop
  from `exit_tn_on_error()` and direct non-zero `tn::fatal` stops. The old
  glibc `on_exit(exit_gid_error_handler, ...)` registration in `main()` is
  gone; `run_main` invokes `exit_gid_error_handler()` exactly once on
  glibc, with the failed context alive and the legacy `parallel_active`
  guard preserved. `exit_tn()` clears `print_gid_error_db_ready` before the
  `target_item` checks: a failed target after a normal end returns 1 but
  writes no error files.
- `input.cc`: `DOF_AMOUNT`, `DOF_LABEL`, `DOF_TYPE` and
  `DOF_SCAL_VEC_MAT` are stored right after `db_initialize()` (end of the
  initialisation part) and again at the end of the input; the GiD print
  reads them. `exit_gid_geometry_ready()` also requires `DOF_LABEL`.

Measured on the 115 expected-error inputs of the suite: every exit status
stays 1; the Professional writes `_error_flavia` files for 68 of them, the
GNU now for 41 of these (before: 0 with that name, 12 as
`<name>.flavia.*`); the 27 others are 19 1D models (`print_gid_6()` returns
at once for `ndim==1`) and 8 stops in the data part or in the parallel
element loop. The GNU also writes them for 25 stops where the
Professional does not stop. Tests: `elasti_poisson_illegal1` (input
check) and `extrude_error1` (after the initialisation; no
`<name>.flavia.*`), markers `EXPECTED_FILE` / `NOT_EXPECTED_FILE` of
`expected_error_ok`.

## Pending

- 1D models (no GiD print at all in the GNU) and the stops in the data part or the parallel
  element loop write no error GiD files.
- The file content follows the GNU GiD writer, not the Professional
  layout (`Nodes not included`, `Natural Coordinates: Given`, results
  per `time`).
- The exit status stays 1 (class D ERROR-EXIT-STATUS).
