# build_and_test — developer

**Status:** complete

The build of the GNU port and the verification layers around it. Each layer
answers a different question; none of them replaces another. The last section is
a table of the layers with the command that runs each one.

## The canonical build: `scripts/build_safe.sh`

`scripts/build_safe.sh` is the only supported way to produce `build/tochnog`.
It sets `LC_ALL=C` so that the numeric comparisons of the script do not depend
on a decimal-comma locale, then it:

1. selects the optional linear solvers that are compiled in and prints the
   resulting list (`TN_SOLVERS_BUILT`; the iterative Bi-CG and the LAPACK band
   LU are always compiled);
2. applies `ulimit -v "$TN_MEMLIMIT_KB"` to the shell, so every compiler and
   every test run inherits one per-process virtual memory cap;
3. runs `make -j1 tochnog` under `timeout 900`, sequentially, with
   `SYS_FILE=sysposix`, `OBJ=o`, `COMPILER_C=gcc`, `COMPILER_CPP=g++ -std=gnu++17`
   and `COMPILER_FLAGS` starting with `-c -O2 -Wall -D_REENTRANT` plus the
   include directories of the solvers in use. `--clean` removes the `*.o` files
   first. A clean build is the reliable one: an incremental build mixes objects
   of different record enums;
4. runs the C++ unit tests (see below) unless they are skipped;
5. counts the remaining `f2c` symbols in the binary with `nm` and reports when
   the count is not zero, because no reference to the Fortran runtime may be
   left in the C++ port;
6. runs the internal suite: the inputs of `scripts/build_safe_tests.txt`, then
   the per-feature file checks, then the individually registered
   `validation-suite/test-2026` inputs.

The run list `scripts/build_safe_tests.txt` holds one `validation-suite/test-2014`
input per line, without the `.dat` suffix; blank lines and `#` comments are
ignored. Each listed input is run from `validation-suite/test-2014` under the
memory cap and `timeout 120`. A non-zero exit status is a failure even if its
file checks pass, except for the explicit `tslv_override` compatibility case:
that case is accepted only when `SUPERLU_A` is empty and the output says that
the requested solver is not compiled in the binary. Inputs that must stop with
an error, and the whole `validation-suite/test-2026` suite, are not in the
list: the script registers
them one by one with `run_ok`, `expected_error_ok` and `msf_error_ok`, and the
file and standard-output checks report through `check_ok`, `check_fail` and
`check_skip`. The script exits 1 when any run or any check failed.

Environment variables it honours:

| Variable | Default | Effect |
|---|---|---|
| `TN_EXTRA_FLAGS` | empty | appended to the compile flags of every object and to the link of the binary |
| `TN_BIN` | `tochnog` | name of the output binary under `build/`; the quality builds use it so they never overwrite `build/tochnog` |
| `TN_MEMLIMIT_KB` | 4000000 | virtual memory cap per process, applied with `ulimit -v` to the compilers, the unit tests and every suite run |
| `TN_SKIP_SUITE` | `0` | `1` stops after the compile, the unit tests and the `f2c` check |
| `TN_SKIP_UNIT` | `0` | `1` skips the C++ unit tests |
| `TN_CHECK_ONLY` | `0` | `1` skips the build and runs the suite on the existing `build/$TN_BIN`, failing if it does not exist |
| `TN_SOLVERS` | `auto` | `auto`, `minimal`, or a comma list of `superlu`, `suitesparse`, `amgcl`, `mkl_pardiso`; an explicitly requested solver that is not installed stops the build |

How to run it:

```
scripts/build_safe.sh --clean
TN_CHECK_ONLY=1 scripts/build_safe.sh
```

The `makefile` targets `audit`, `asan` and `ubsan` call the same script with
`TN_EXTRA_FLAGS` and a separate `TN_BIN` (`tochnog-audit`, `tochnog-asan`,
`tochnog-ubsan`), so the quality builds never overwrite `build/tochnog`. The two
sanitizer targets also set `TN_MEMLIMIT_KB=unlimited`, because a sanitized
binary reserves its shadow space through `mmap` and aborts under `ulimit -v`.

## The C++ unit tests in `tests/unit/`

`scripts/unit_tests.sh` compiles every `tests/unit/*.cc` into an object in a
temporary directory with `g++ -std=gnu++17 -c -O0 -g -iquote .` plus the flags
the caller passes as `UT_FLAGS`, links the object with every `*.o` of the last
build except `tn.o` (the `main` of the program) plus the link libraries passed
as `UT_LIBS`, and runs it under the same memory cap and `timeout 120`. It exits
1 when a test does not build or does not exit 0, and it prints the last line of
each test's output. `scripts/build_safe.sh` calls it right after the build and
passes the compile and link flags of the objects it just produced, so the tests
run against the current binary's objects.

What they prove is the contract of the C++ layer, in process: the run context
and its teardown (`run_context_test.cc`, `p3_lifecycle_test.cc`), the worker pool
and the per-run state (`worker_state_test.cc`, `p3_worker_failure_test.cc`,
`init_state_test.cc`, `input_state_test.cc`, `serial_state_test.cc`,
`solver_state_test.cc`, `print_state_test.cc`), the record table and the
database API (`record_table_test.cc`, `db_api_test.cc`), the error path and its
statuses (`error_path_test.cc`), the string-formatting helpers of `tn_format.h`
(`p5_strings_test.cc`), and the values of the record and version enums
(`small_enums_test.cc`).

They are not output evidence. A passing unit test says nothing about the
numerical result of a model or about the bytes of a `.dbs` file: that is what
the validation suite and the output baseline are for.

## The validation suite

`validation-suite/test-2014` is the historical suite. `scripts/build_safe.sh`
runs the subset named in `scripts/build_safe_tests.txt` and then runs the file
and standard-output checks that read the `.dbs` records and the files those runs
leave in the directory. Some of those outputs are appended by successive runs,
so the script removes them before the loop.

`validation-suite/test-2026` is the current suite. Every input is registered
explicitly in `scripts/build_safe.sh`:

- `run_ok <dir> <name>` runs the input and requires exit status 0;
- `expected_error_ok <dir> <name>` runs an error input (below);
- `msf_error_ok <name> <message>` requires exit status 1 and one exact message.

A normal test carries its expectations in the input as `target_item` and
`target_value` records, which `exit_tn()` in `miscel.cc` checks at the end of a
run (unless `check_target` is `-no`). A failed target therefore shows up as a
non-zero exit status, so **exit status 0 means the model ran and every target of
the input was met**.

An error input marks its expectation in the comments of the `.dat` file:

| Marker | Requirement |
|---|---|
| `EXPECTED_ERROR: <text>` | the run must stop with exit status 1 and its output must contain `<text>` as a fixed string |
| `EXPECTED_FILE: <name>` | `<name>` must exist in the test directory after the stop; it is deleted before the run |
| `NOT_EXPECTED_FILE: <name>` | `<name>` must not exist in the test directory after the stop |
| `NOT_EXPECTED: <text>` | the output must not contain `<text>` |

`expected_error_ok` fails when the marker is missing, when a clean run happens
or when a different error is reported. The four markers turn the error contract
into a check: which status, which message, which files the error stop leaves
behind and which spurious follow-up message it must not print.

A suite pass is therefore: every registered run has the status its registration
expects, every target of a normal input is met, every error input produces its
exact message and its exact file set, and the file and standard-output checks of
`scripts/build_safe.sh` read the expected values from the records.

## `scripts/output_baseline.sh`

The output baseline compares two binaries, or one binary against a frozen
reference, on the whole corpus: the exit status, the standard output and every
file a run writes, byte for byte.

| Subcommand | Effect |
|---|---|
| `run <binary> <outdir> [input_dir ...]` | copies each input directory into a scratch area (the repository is never written), runs every `*.dat` with the binary under the memory cap and a timeout, and records per input `rc`, `stdout` (standard output and standard error) and `files/` (every file the run created or modified) |
| `compare <outdir_a> <outdir_b>` | prints the inputs whose `rc`, `stdout` or files differ and exits 1 when any does |
| `snapshot <snapdir> [input_dir ...]` | freezes the input directories once, with a hash of their contents |
| `normalize <outdir>` | re-applies the file normalization rules to an existing baseline |

The default input directories are `validation-suite/test-2014`,
`validation-suite/test-2026` and `external-downloads/sfnet/extracted`. Each
output directory also receives a `MANIFEST` with the binary path and hash, the
shard count, the processor setting and the input hash; `compare` refuses two
baselines taken from different inputs.

Normalization is limited to content that differs between two runs of the *same*
binary: the `stdout` filter drops the two lines that carry the executable name
and the CPU time, and the file rules replace `time_at_start`,
`time_calculation` and `tochnog_version` in a `.dbs`, the `1UDATE` and `1UTIME`
header lines of an `.frd`, and the timestamp of a `.gz` file (which is replaced
by its decompressed content before the rules are applied). Every other byte is
compared.

One path is excluded from the comparison as run-dependent by construction:
`test-2026/pool_nested_exit_error1/stdout`, whose trace depends on which worker
reaches the error first. `TN_BASELINE_IGNORE` adds an extended regular
expression of further paths. `TN_BASELINE_JOBS` (1 to 4) selects the number of
shards and must match between the two baselines, `TN_BASELINE_TIMEOUT` the limit
per input, `TN_BASELINE_SCRATCH` the scratch directory, `TN_BASELINE_INPUTS` a
frozen snapshot, and `TN_BASELINE_PROCESSORS` fixes the thread count through
`TOCHNOG_OPTIONS_PROCESSORS`; the standard output of a parallel run has no fixed
line order, so stdout is only comparable with one processor.

## `scripts/audit_db_buffers.py`

`scripts/audit_db_buffers.py` audits every fixed-size scratch buffer that is
passed to a database read: `db()`, its typed wrappers `db_get()`,
`db_get_if_exists()`, `db_get_check()` and `db_put()`, `get_group_data()` and the
`array_*()` helpers.

The getter writes the stored length of the record, at most `data_length[idat]`,
into the caller's buffer. A local buffer that is shorter than that length
overflows as soon as the record holds more values than the buffer has elements:
in the input with more values, or in a record whose `data_length` was raised for
a different caller. It is a stack overflow that `-O2` exposes and that stays
hidden in an unoptimized build. The audit reads the metadata from both
`database.cc` and `db_records.cc`, evaluates a run-time length at its upper
bound (`MDIM`, `MUKNWN`, `MPUKNWN`, `MPRINC`, `MPOINT` and `3` for `nder`),
resolves each buffer from the nearest declaration in the same function and
reports every call where the buffer is smaller than the record.

Usage:

```
python3 scripts/audit_db_buffers.py
python3 scripts/audit_db_buffers.py --all --tsv audit.tsv
```

It exits 0 when there is no hit and 1 otherwise, so it works as a gate.
`--all` also lists the calls to review (a record chosen at run time behind a
`db_type()` check) and the calls whose buffer size cannot be resolved, and
`--tsv` writes one row per scanned call. The contracts it enforces on the callee
side — `geometry()` always writes `MDIM` values, `msf_element_rule()` writes
three — are part of [db_buffer_contract](db_buffer_contract.md).

## The factory gates

`scripts/factory/gate.sh <label> [quick|full]` is the gate of the C++ port. It
builds the **committed** state, not the working tree: it exports
`git archive HEAD` into a work directory, links `external-downloads` into it and
serializes the whole machine through one lock, so only one clean build and at
most four `tochnog` jobs run at a time.

- `quick` runs `scripts/build_safe.sh --clean` with `TN_SKIP_SUITE=1` and
  `TN_SKIP_UNIT=1`, then the buffer audit.
- `full` runs the clean build with the unit tests, reported as their own step
  (a failing or unbuildable test is named with `!! unit test` and fails the
  gate), the suite, the buffer audit, and the byte-identical comparison of the
  suite and corpus output against the frozen C oracle. That comparison runs
  `scripts/output_baseline.sh run` with `TN_BASELINE_INPUTS` pointing at the
  oracle inputs, `TN_BASELINE_PROCESSORS=1` and `TN_BASELINE_JOBS=4`, and then
  `compare` against the oracle output.

The report is written to `$TN_FACTORY_DIR/reports/<label>.txt` and its last
line is `GATE PASS` or `GATE FAIL: <step>`. Differences the owner accepted as
deliberate are listed in `odd/factory/accepted-diffs.txt` in the tree under
test; the gate passes them to `TN_BASELINE_IGNORE`, and the report names each
accepted difference instead of dropping it silently.

`scripts/factory/docs_gate.sh <label>` is the gate for a unit that changes no
code. It checks the committed `HEAD` against its merge base with
`port/integration`: every changed path must match a line of the unit's allowed
edit surfaces, no source, header, makefile or test input may change,
`scripts/docs/check_pages.py` must find no broken link in the changed `.md`
files, and every command listed for the unit runs with `bash -c` under a 900 s
timeout and must exit 0. Its report also ends with `GATE PASS` or `GATE FAIL`.

## Layer, proof and command

| Layer | What it proves | How to run it |
|---|---|---|
| Clean build | the committed sources compile and link in the canonical configuration | `scripts/build_safe.sh --clean` |
| C++ unit tests | in-process contracts of the C++ layer: run context, record table, run state, error path, worker pool | run by `scripts/build_safe.sh` after the build; `scripts/unit_tests.sh` directly with `UT_FLAGS` and `UT_LIBS` |
| Buffer audit | no fixed-size scratch buffer is shorter than the record it receives | `python3 scripts/audit_db_buffers.py` |
| Internal suite | the targets, the error stops and the output files of the registered inputs, on exit status as well as content | run by `scripts/build_safe.sh` |
| Output baseline | exit status, standard output and every written file are byte-identical between two binaries | `scripts/output_baseline.sh run` then `scripts/output_baseline.sh compare` |
| Factory gate | a committed state passes build, unit tests, suite, audit and the frozen-oracle comparison | `scripts/factory/gate.sh <label> full` |
| Documentation gate | a documentation-only unit stays inside its edit surface, its links resolve and its commands pass | `scripts/factory/docs_gate.sh <label>` |

## History

This page was written for the developer manual to describe the build and the
verification layers of the current tree.
