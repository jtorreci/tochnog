# second_run_matrix: the P3.8b second-run acceptance matrix

Stage **P3.8b** of [p3_database_plan](p3_database_plan.md) (plan section 5, wave 6 team B,
`odd/factory/w6-team-b.md`). The matrix is the acceptance evidence of the embedded lifecycle of
P3.8: a calculation that runs twice in the same process must give the same bytes as the same
calculation in a fresh process.

Status of this page: the matrix runs and passes against a build that contains `tn::run_main`
(wave 6 team A is merged; the tester built the test against the `w6-team-b-q1` gate objects and
ran it: 181 checks pass, 0 fail, in about 7 s with one job). The frozen-output gate is a second,
separate piece of evidence, still required. Plan section 5: "A successful first run, a unit
suite, or the absence of a crash is not second-run evidence. All six cases and the normal
frozen-output gate are required before M19 exposes sequential reentrancy."

## What it is

The matrix runs calculations through `tn::run_main` (the embedded entry declared in `tn_run.h`),
the only entry the test uses: `initialize()`, `input()`, `top()` and `exit_tn()` are never called
by it. Each run happens in a forked child, in its own directory, with the same input basename, so
the path text can not confound the byte comparison. The result of a run in a fresh process is the
reference of the same run in a process that already ran other calculations.

No production source file changed in this stage, and no behaviour changed: the matrix only runs
the existing code through the embedded entry.

## The harness

| File | Content |
|---|---|
| `tests/unit/p3_second_run_test.cc` | the six cases of plan section 5 and the component check of the database reset |
| `tests/unit/p3_second_run_support.h` | the harness: the temporary directories, the forked child, the console capture, the byte comparison and the input rewriting |

The support header declares `tn::run_main` with the GNU `weak` attribute. The test therefore links
in a build without `tn_run.cc`: the address of the entry is then null, the test prints `SKIP:
tn::run_main is not in this build; the embedded entry of wave 6 team A is not merged` and ends
with zero checks. With `tn_run.cc` in the build, the weak reference binds to the strong definition.

Every sequence of runs happens in one forked child:

- the child creates one directory per run under a fresh `mkdtemp` root (`/tmp/p3_second_XXXXXX`),
  writes the input as `<basename>.dat` in it and changes into it, so the output file names of a
  run depend on the basename only;
- the console output of the run is captured in `stdout.txt` and `stderr.txt` inside the run
  directory; the child restores the previous descriptors after the run and flushes the streams
  before it does;
- the child reports the status returned by `tn::run_main` and its thread count before and after
  every call through a pipe to the parent;
- a run that ends the process instead of returning a status is detected: the child dies, the jobs
  after it stay empty and the test reports the failure. This is the expected symptom when the
  error path is not routed through the boundary yet;
- the child has an alarm of 100 s, so a run that hangs fails the test instead of the gate.

The comparison of two runs covers the exit status, the captured stdout, the captured stderr and
every other file of the run directory, byte for byte. The run-dependent bytes the frozen-output
gate also strips or replaces are normalized first, the same way `scripts/output_baseline.sh` does:
the console lines `Tochnog GNU executable: ...` and `CPU time: ...` (`filter_stdout`), the
`time_at_start` / `time_calculation` / `tochnog_version` records of a `.dbs` and the `1UDATE` /
`1UTIME` header of a `.frd` (`normalize_text`); every other byte stays part of the comparison. A
mismatch is reported with the case, the run, the name of the file and the offset of the first
differing byte. The thread count of the child (`/proc/self/task`) before and after every call is
the evidence of the "no live worker after the call" of case 4; a joined thread can still be
listed for a short window, so the count is read again until it returns to the value before the
call (`settled_thread_count`, the retry of wave 6 team A finding F8); the check is skipped on a
platform that does not expose the count.

The number of processors of an input is set by rewriting the input text
(`p3s::with_processors`): a line with the `options_processors` (or `processors`) keyword is
replaced, an input without one gets the keyword after its `end_initia` line, and the comment block
of the input is left alone.

## The six cases

Plan section 5 asks for six cases and the normal frozen-output gate. The inputs are read from the
repository when the test runs; the test never reads the Git history or a fixed commit.

| Case | What it runs | Input |
|---|---|---|
| 1, the same input twice | the input in a fresh process (the reference) and twice in one process; the two runs of the sequence must equal the reference | `validation-suite/test-2026/p3_output_sequence1.dat` |
| 2, A/B/A contamination | A, then B, then A in one process; the second A must equal the reference A, and B must really differ from A, so the case is not vacuous | A: `validation-suite/test-2026/p3_output_sequence1.dat`, B: `validation-suite/test-2026/control_post_element_force1.dat` |
| 3, failure then success | a failing input and then the same valid input in one process; the failure must keep its status and its diagnostics, and the valid run after it must equal the reference valid run | the failures below, the valid input `validation-suite/test-2026/p3_output_sequence1.dat` |
| 4, the thread matrix | the cases 1-3 with `options_processors 1` and with `options_processors 4`, plus the thread count before and after every call | the inputs of the cases 1-3 |
| 5, fresh against reset | two fresh contexts must give the same bytes; as a component check, a cleared and re-initialized `tn::Database` must hold the same dense and long records as a fresh one | `validation-suite/test-2026/p3_output_sequence1.dat` and the component check below |
| 6, print and state coverage | every item of the plan below, twice in one process and compared with the same input in a fresh process | the table below |

The three failure kinds of case 3:

| Failure | Input | Symptom |
|---|---|---|
| an unknown input | `validation-suite/test-2026/second-run/unknown_keyword1.dat` (a new input of this unit) | the parser stops with `Error in data part.` and the status is 1 |
| a `db_error` | `validation-suite/test-2026/change_dataitem_short_record_error1.dat` | `Error detected for data item : change_dataitem` |
| a fatal error in a worker | `validation-suite/test-2026/bounda_baseline_correction_error1.dat` | `Error: bounda_baseline_correction needs at least 3 time steps`, raised inside the parallel element loop of `elem.cc`, so with more than one processor it is raised in a worker thread |

The component check of case 5 builds the dense records `ELEMENT` and `NODE` and the long records
`BOUNDA_TIME` and `ELEMENT_DISTRIBUTE` in the database of the run, clears and re-initializes it,
writes the same records again, and compares the result with the same records written in a fresh
`tn::Database` of a second context. It is a check of the storage boundary, not a run reset: plan
section 5 states that a full run is accepted only with a fresh context. The same component
boundary is checked by `tests/unit/db_api_test.cc`.

## The items of case 6

| Item of plan section 5 | Input |
|---|---|
| sequential `.dbs`, Gmsh, Tecplot and VTK prints | `validation-suite/test-2026/p3_output_sequence1.dat` |
| history smoothing | `validation-suite/test-2026/control_print_history_names1.dat` |
| GiD error files | `validation-suite/test-2026/elasti_poisson_illegal1.dat` |
| solver fallback announcements | `validation-suite/test-2026/pardiso_bicg_fallback1.dat`, with the environment variable `TN_PARDISO_SUPERLU_MB=16` |
| plastic warnings | `validation-suite/test-2026/materi_plasti_maximum_iterations_default1.dat` |
| post-force previous velocity | `validation-suite/test-2026/control_post_element_force1.dat` |
| map cache | `validation-suite/test-2026/control_mesh_map1.dat` |
| MPC cache | `validation-suite/test-2026/geometry_mpc1.dat` |
| negative-seed random generator | `validation-suite/test-2026/cdist_two_records1.dat` |

The forced SuperLU failure needs the same memory budget as the suite case
`pardiso_bicg_fallback1.dat`, so the fallback announcement appears once per run.

## How to read a failure

The test prints one `FAIL:` line per failed check and a final summary line
`p3_second_run_test: <n> passed, <n> failed`. A `FAIL` line names the case, the run and, for a
file, its name and the offset of the first differing byte.

A failure that comes from the production state is a finding for wave 6 team A, the owner of the
embedded entry; a failure that comes from the harness is a bug of the matrix itself. The usual
findings:

| Finding | Meaning |
|---|---|
| the failing run ends the process instead of returning its status | the error path is not routed through the boundary of `tn::run_main`; the runs after the failure never happen |
| the second run of the sequence differs from the reference in a `.dbs` | state of the previous run leaked into the next one |
| the file sets of the two runs differ | a counter or a file name survived the previous run |
| the thread count after a call is higher than before it | a worker survived the context |

A difference in a run-dependent byte is already normalized before the comparison, so it is never
reported: a `CPU time:` / `Tochnog GNU executable:` console line, a `time_at_start` /
`time_calculation` / `tochnog_version` `.dbs` record, or a `1UDATE` / `1UTIME` `.frd` header. A
reported difference is therefore real run state, not run-dependent timing.

## How to add a case

**A new item of case 6.** Write the input under `validation-suite/test-2026/second-run/` with a
comment block that says what it pins and why, and add the item and its input to the table above.
Prefer an existing suite input when one covers the item; the table cites them.

**A new failure kind of case 3.** Write an input that stops the run and add it to the table of the
failure kinds. The matrix expects the failure to return a status through `tn::run_main`, not to
end the process; a run that ends the process is reported as a failure.

**A new case of the plan.** Add it to `run_matrix()` of `tests/unit/p3_second_run_test.cc` and
describe it in this page. The harness gives the reference run, the sequence run, the byte
comparison and the report; a case is a reference run plus a sequence and the comparisons.

The test is compiled and linked by `scripts/unit_tests.sh` with the objects of the build except
`tn.o`, and it gets 120 s. The whole matrix runs in about 10 s with one job.

## Hardcoded parameters

- The paths of the inputs, all under `validation-suite/test-2026/`.
- The basename of a run directory: the name of the input file without its extension, the same in
  every run, so the output file names of two runs are comparable.
- The names `stdout.txt` and `stderr.txt` of the console capture inside a run directory.
- `TN_PARDISO_SUPERLU_MB=16` for the forced SuperLU failure of the case 6.
- The alarm of 100 s of the child.
- The retry window of the thread count after a call: 20 reads, 5 ms apart.
- The normalization of the run-dependent console lines and file records, with the same markers
  as the frozen-output gate.
- The weak declaration of `tn::run_main` in the support header.

## Differences with the Professional version

None: the matrix changes no behaviour, it only runs the existing code through the embedded entry.
