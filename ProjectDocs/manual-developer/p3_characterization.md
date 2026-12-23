# p3_characterization: the P3.0 characterization harness

Stage **P3.0** of [p3_database_plan](p3_database_plan.md) (plan section 4, row P3.0; wave 3 team A,
`odd/factory/w3-team-a.md`). Status of the P3.0 row: **implemented; see the team Log for the latest gate verdict** (this page;
the plan itself is not edited).

## What it is

Before any state moves into `Database` / `RunContext`, the current behaviour is pinned by tests that run
against the unmodified code. Every later P3 stage keeps them passing: a test that fails after a state move is
the regression, and the expectation is never adjusted to the change.

No production source file changed in this stage.

## What is pinned, and where

### Unit tests (`tests/unit/p3_*.cc`, run by `scripts/unit_tests.sh` from `scripts/build_safe.sh`)

| File | Behaviour pinned through the public free API |
|---|---|
| `p3_math_rng_test.cc` | `scalar_ran_uniform` / `scalar_ran_normal` (`math.cc`): the ran1 sequence of seed -5 (numbers computed independently from the Numerical Recipes algorithm), a negative seed reinitializes (same seed, same numbers; another seed, other numbers), a positive `idum` continues the stream of the last negative seed, the normal generator consumes uniforms in pairs and caches every second value, and **the cached value is not cleared by a negative reseed**. The generator is process-wide static state today (plan 2.2, `math.cc:747-817`); P3.4 moves it into the run context. |
| `p3_input_define_test.cc` | `input()` (`input.cc`) driven in a forked child inside a temporary directory, as `tn.cc` does (`initialize()`, `data_file`, empty `tn.dvd`): a `start_define` word expands to its strings in an integer record (`options_processors`), nested `start_arithmetic` blocks (an earlier arithmetic word inside a later one, `plus` / `minus` / `multiply` / `divide` left to right, a negative operand), `start_if ... end_if` applies its records when the define is `true` and skips them when it is `false`, while `start_if_not ... end_if_not` does the converse; `include` reads the words of another file in place and the main input continues after it, `print_define` / `print_arithmetic` echo the blocks, and a define started inside a define block stops with `Error in data part.`, `Error detected for define: : <word>` (the two-string `pri()` adds its own `: ` to a text that ends with one), `You cannot start a define inside a define block.` and exit status 1. The echoes are written at the end of `input()`, the arithmetic block before the define block, one word per line. P3.3 moves the parser state. |
| `p3_solver_fallback_test.cc` | The first **in-process calculation**: `initialize()`, `input()`, `top()`, `exit_tn(-YES)` in a forked child, without `main()`. (1) `-matrix_pardiso` announces once per process which solver stands in (`solving with the SuperLU direct solver (Bi-CG if SuperLU fails)` in a build with SuperLU, else `falling back to the iterative Bi-CG solver`), and not again on later solves (`warned_pardiso`, `so.cc`). (2) With the `pardiso_bicg_fallback1` block under `TN_PARDISO_SUPERLU_MB=16` the SuperLU factorization fails and `Warning: SuperLU failed for -matrix_pardiso - falling back to the iterative Bi-CG solver (for the rest of the calculation)` appears exactly once (`warned_pardiso_bicg`, `solve_pardiso_superlu_failed`); the run ends with status 0. (3) The `.dbs` files of the in-process run are byte-identical to those of the command-line binary of the same build (`build/tochnog`, resolved to an absolute path before the CLI child changes directory), when the binary is present next to the test; otherwise the comparison prints `SKIP`. |
| `p3_worker_failure_test.cc` | A worker that fails inside a **nested** dispatch (`parallel_sys_routine` called from a worker, `sysposix.cc`) while it holds the shared data lock: the lock is released, the other scheduled workers finish, the dispatch rethrows with the status of the failed worker (23, and also 0), the diagnostics written through the console sink before the failure are kept in call order and nothing else is added, the nested dispatch runs in the worker's own thread with the whole loop range (`parallel_sys_next_of_loop`), the pool dispatches again afterwards, and in command-line mode the failure exits with status 23 and the bytes written before it. The command-line child is forked **before** the first dispatch of the test process: the worker pool of `sysposix.cc` is process-lifetime state and a forked child does not inherit its threads, so a child forked after a dispatch would wait forever for workers it does not have (found by the first full gate, `w3-team-a-f1`). Reuses the patterns of `error_path_test.cc`. |

The expected values are plain numbers and strings inside the tests. No test reads Git history or a fixed
commit. The in-process runs write only inside their own `mkdtemp` directories (`/tmp/p3_*`), removed at the
end; they use the console sink, not a captured `stdout` of the test process.

### Validation-suite cases (`validation-suite/test-2026/p3_*.dat`)

Registered in `scripts/build_safe.sh` next to the C146 `-separate_sequential` checks, with the isolated
`pv_case` runner (own directory per case):

| Case | Pinned |
|---|---|
| `p3_output_sequence1.dat` | First-run output sequence names: a two-step calculation with `control_print_database`, `_vtk`, `_gmsh` and `_tecplot` `-separate_sequential` writes exactly `<base>_0000.{dbs,msh,plt,vtk}` and `<base>_0001.{dbs,msh,plt,vtk}`, the second database at `time_current 0.2`, and leaves an empty `tn.tmp`. Counters start at 0000 (`dbs_sequential`, `vtk_sequential`, `tecplot_sequential`, the Gmsh counter; plan 2.4 and 6, "Output sequence and formatting drift"). |
| `p3_dbs_first_run1.dat` | First-run `.dbs` content with an analytic result: a `bar2` with both nodes at velocity 1 moves rigidly, so `disx` equals the time at both nodes; `_0000.dbs` (t = 0.5) and `_0001.dbs` (t = 1) are checked, the final `<base>.dbs` keeps the `element`, `node` and `dof_label` records (including their current whitespace), and the file set is exactly the three databases. |

### In-process lifecycle driver

`p3_solver_fallback_test.cc` contains the driver (fork, temporary directory, `initialize()` / `input()` /
`top()` / `exit_tn()`), used twice. It needs no production change for a **first** run in a fresh process.

What P3.1 must provide for a second run in the same process (the driver does **not** attempt it, because
today it is not supported and the result would pin a defect):

- a `RunContext` whose construction resets the state `initialize()` leaves untouched today (plan 2.2:
  `ndim`, `nder`, `npuknwn`, `nuknwn`, dof offsets, `options_*`, `check_*`, the `post_*` and `calcul_*`
  flags) and a `Database` whose construction clears the records of the previous run;
- the parser state of `input.cc` (define and arithmetic words and values, `using_if`, include stream)
  rebuilt per run, so the same input reads identically after a previous run;
- a worker pool owned by the run (P3.1 shell, P3.5 per-run teardown), so a failure-then-success sequence
  has fresh workers and a released data lock;
- the one-shot flags of the solvers and printers (`warned_pardiso`, `warned_pardiso_bicg`, the
  `announced` flags of `so_linear.cc`, the `*_sequential` counters) reset per run, so the second run
  announces again and numbers its files from 0000.

Once these exist, extend the driver to run the same input twice in one child and compare the second
outputs with the first, as the plan's section 5 case 1 requires.

The second-run acceptance matrix that this paragraph asks for now exists, as
`tests/unit/p3_second_run_test.cc` with its harness `tests/unit/p3_second_run_support.h` and its page
[second_run_matrix](second_run_matrix.md) (wave 6 team B, P3.8b). It drives every run through the
embedded entry `tn::run_main` of `tn_run.h` instead of `initialize()` / `input()` / `top()` /
`exit_tn()`, and it implements the six cases of the plan's section 5: the same input twice, A/B/A
contamination, a failure followed by the same valid input (an unknown input, a `db_error` and a
fatal error in a worker), the thread matrix with one and with four processors, fresh against reset
contexts and databases, and the print and state coverage (the sequential database, Gmsh, Tecplot
and VTK prints, the history smoothing, the GiD error files, the solver fallback announcements, the
plastic warnings, the post-force previous velocity, the map and MPC caches and the negative-seed
random generator). The driver of this page keeps its own first-run behaviour and its own
expectations; the matrix compares a run in a fresh process with the same run in a process that
already ran other calculations, byte for byte.

## How to add a case

**A unit test.** Add `tests/unit/p3_<topic>_test.cc` (a standalone program with `main()`, compiled against
the build objects except `tn.o`; see `scripts/unit_tests.sh`). Print `FAIL: <what>` for every failed
check, end with one summary line and return 0 only when all passed. Read the behaviour through the public
free API (`tochnog.h`); when a full input or calculation is needed, fork, `chdir` into a `mkdtemp`
directory, write the input there and follow the `tn.cc` sequence. Remove the directory's files and the
directory before returning. Compare exact values and bytes; never read Git history or a fixed commit.
Two limits of the test process: the console sink captures what the program writes, so pin the text the
program really prints (read it from the source or from one run before writing the expectation); and the
worker pool is process-lifetime, so fork any child that needs the default exit mode before the first
`parallel_sys_routine` of the test. A test is only committed after it was compiled and run against the build
objects, see `scripts/unit_tests.sh`.

**A suite case.** Add `validation-suite/test-2026/p3_<topic>_<n>.dat` with a comment block that says what is
pinned and why, then register it in `scripts/build_safe.sh` in the P3.0 block with `pv_case <name> '<one
line description>' '<shell condition>'`: the condition runs in the case's own directory with `$t` the base
name and must exit 0 when the pinned files and contents are found. Prefer byte-exact checks (`ls` lists piped through `LC_ALL=C sort`,
`grep -q` of whole lines) and analytic values; do not rely on locale-dependent file listing order.

## Hardcoded parameters

- `TN_PARDISO_SUPERLU_MB=16` and the `pardiso_bicg_fallback1` block: the smallest configuration known to
  make dgssv fail cleanly (smaller budgets abort inside SuperLU's `intMalloc` instead of returning).
- The RNG seed -5 (and -7, -9) and the first values of its sequence; the bar model of the suite case.
- The unit-test time budget: `scripts/unit_tests.sh` gives each test 120 s; the forced-fallback run takes
  a few seconds of them.

## Differences with the Professional version

None: this stage changes no behaviour. The suite cases use GNU syntax only.
