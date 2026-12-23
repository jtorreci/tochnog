# build_safe_suite

The internal regression suite of `scripts/build_safe.sh` (repaired in F0
T4, 2026-10-05). Developer tooling only: no user-visible feature.

## Implementation

- `scripts/build_safe.sh` builds `build/$TN_BIN` (sequential `make -j1`,
  `g++ -std=gnu++17` / `gcc`, `-O2 -Wall -D_REENTRANT`, memory limits;
  `-I<repo>/third_party/superlu` on the C++ main line, root SuperLU headers on
  the frozen `c-line`), runs the C++ unit tests (`tests/unit/*.cc` via
  `scripts/unit_tests.sh`, unless `TN_SKIP_UNIT=1`), checks that the binary
  references zero `f2c` symbols, and then runs the internal suite over
  `validation-suite/test-2014` and `validation-suite/test-2026` (`.dat` inputs
  versioned, run outputs gitignored).
- Run list: `scripts/build_safe_tests.txt`, one input name per line
  (`#` comments, blank lines ignored). Restored from the full
  pre-incident loop (`git show 2488c4a^:scripts/build_safe.sh`) minus
  `reset1` (input lost) and `materi_direct_auto` (expected-error test,
  checked by `expected_error_ok`), plus `gforce7` and the eleven
  `tsup_*` tests: 226 runs.
- Each run: `timeout 120` under `ulimit -v $TN_MEMLIMIT_KB`, stdout in
  `/tmp/<test>_safe.out`. A run with rc != 0 is recorded in
  `RUN_FAILED`.
- File checks: `check_ok` / `check_fail` / `check_skip` (counted in
  `N_CHECK_OK` / `N_CHECK_FAIL` / `N_CHECK_SKIP`; `check_skip` marks checks
  that require an optional solver omitted via `TN_SOLVERS`). Expected-error
  tests and isolated checks across `validation-suite/test-2014` and
  `validation-suite/test-2026` run outside the loop (`msf_error_ok`,
  `expected_error_ok`, `run_ok`, `pv_case`).
- `expected_error_ok` reads the `EXPECTED_ERROR: <text>` marker of the
  input (rc 1 and the text in the output). An optional
  `NOT_EXPECTED: <text>` marker fails the check when the output holds
  that text (C197, 2026-12-15: `elasti_poisson_illegal1` checks that no
  "Error detected for data item" follows the input error).
  Optional `EXPECTED_FILE: <file>` / `NOT_EXPECTED_FILE: <file>` markers
  (removed before the run) fail the check when the stop did not write /
  did write that file in the test directory (ERROR-EXIT-PRINT,
  2026-12-19: `<name>_error_flavia.*` in `elasti_poisson_illegal1`,
  `extrude_error1`).
- Gate at the end: the build fails when any check failed OR any run of
  the loop returned non-zero (`runs fallidos: N/M: <names>`). Summary
  lines: `==> Linear solvers compiled in: <TN_SOLVERS_BUILT>` and
  `==> Checks: <ok> OK / <fail> FALLO / <skip> SKIP; runs: <ok>/<total> OK`.
- Environment variables: `TN_SOLVERS` (`auto` | `minimal` | comma list of
  `superlu`, `suitesparse`, `amgcl`, `mkl_pardiso`), `TN_EXTRA_FLAGS`,
  `TN_BIN`, `TN_MEMLIMIT_KB`, `TN_SKIP_UNIT=1` (skip `scripts/unit_tests.sh`),
  `TN_SKIP_SUITE=1` (skip the `.dat` suite; unit tests still run unless
  `TN_SKIP_UNIT=1`) and `TN_CHECK_ONLY=1` (no build or unit tests: run the
  `.dat` suite on the existing `build/$TN_BIN`, error if it does not exist).
- On the C++ main line, `scripts/factory/gate.sh <label> [quick|full]` wraps
  clean `git archive` builds under a machine-wide lock (`quick`:
  `TN_SKIP_SUITE=1 TN_SKIP_UNIT=1 scripts/build_safe.sh --clean` plus
  `python3 scripts/audit_db_buffers.py`; `full`: full `scripts/build_safe.sh
  --clean`, buffer audit and `scripts/output_baseline.sh` comparison against
  the frozen C oracle).

## Changes in F0 T4

- Removed the post-incident "reduced mode" (switch on the existence of
  `msf_beam2d.dat`): the full set of file checks always runs.
- Kept ONE set of `tsup_*` + `gforce7` checks (the former reduced-mode
  set, as `tsup_check` calls). The former full-mode duplicate was
  deleted: its targets described pre-incident inputs and its
  `rg -a "<record>" 1 0 <file>` calls never matched. `tsup_gap` and
  `tsup_tcap` now really check (the reduced versions exited on the
  first record / lacked an `END` exit).
- Restored `dpline_move.dat` (line 40 coordinates `0.5 0.5 0.5 0.6`) and
  `dpline_method.dat` (top nodes at y = 1, `node_start_refined` records):
  the regenerated copies held the post-run state (moved line, deformed
  mesh) and failed their checks.

## Result

- Historical F0 T4 snapshot (2026-10-05, binary with the `element_dof` fix):
  `TN_CHECK_ONLY=1`: runs 226/226 OK, checks 92 OK / 9 FALLO (the 9 inputs
  `msf_errors_{nogroup,bothdir,3dnodir,3dnoref,refcount,posttype,3dbothdir,3drefcount}`
  and `tslv_zip` had not been regenerated yet).
- Current state (2026-12-23): all 9 lost inputs were regenerated and versioned
  in `validation-suite/test-2014/`; the frozen C line (`c-freeze-2026-12-22`)
  passes at 1993 OK / 0 FALLO (`226/226` runs) and the C++ main line at
  1996 OK / 0 FALLO (`226/226` runs) plus all `tests/unit/*.cc` binaries.

## Pending

- The `tsup_*` targets are the regenerated-input values; their derivation
  comments refer to the original Sprint 13 models.
