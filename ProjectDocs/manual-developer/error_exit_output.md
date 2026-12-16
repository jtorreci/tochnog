# error_exit_output (developer)

## Where

`miscel.cc` `exit_tn_on_error()`: prints the routine / node / element
stacks, then `print_database( -1, VERSION_NORMAL, -EVERYTHING )` and
`print_gid( -YES, -1 )`, then `exit(TN_EXIT_STATUS)`.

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
and `NODE_DOF_START_REFINED`; `exit_tn_on_error()` calls `print_gid()`
only then. The database print is unchanged. It returns a `bool`: the
Tochnog `YES` / `NO` are enum values and both are non-zero, so `NO`
cannot be used as a false condition.

Verification: `elasti_poisson_illegal1` / `_illegal2` (`NOT_EXPECTED`
marker of `expected_error_ok`, see
[build_safe_suite](build_safe_suite.md)); old/new binary comparison on
the 111 expected-error inputs of the suite: only these two changed (the
other differences are the thread order of error lines, which also
differs between two runs of the same binary).

## Pending

The Professional names the error print `<name>_error_flavia.*` and
writes it also before the initialisation (from the input coordinates);
the GNU writes `<name>.flavia.*` after it and nothing before. Not a
convergence target so far (no test reads the error print).
