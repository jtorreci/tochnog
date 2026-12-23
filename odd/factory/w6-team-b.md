# Wave 6, team B: P3.8b second-run acceptance matrix

Branch `port/w6-team-b`, based on `port/integration`. Rules: `odd/factory/RULES.md`. Spec:
`odd/tasks/cpp-port-factory.md` T7h (S4, S7); plan: `ProjectDocs/manual-developer/p3_database_plan.md` section 5
(the matrix, read it whole) and 6. Background: `p3_characterization.md` (the P3.0 in-process driver),
`run_context.md`, `worker_state.md`.

Hard constraint: you write tests, inputs and documentation only; production code is not yours. Outputs stay
byte-identical to the frozen C oracle (full gate). Tests never read Git history or a fixed commit. Work in bounded
chunks, commit after each, report progress in the Log.

## Unit

Plan section 5: "A successful first run, a unit suite, or the absence of a crash is not second-run evidence. All six
cases and the normal frozen-output gate are required before M19 exposes sequential reentrancy."

1. **Entry.** Call only `tn::run_main` as declared in `tn_run.h` (team A implements it in parallel; until their
   merge your tests compile but do not link, which is expected). Do not call `initialize()` / `top()` /
   `exit_tn()` directly.
2. **Harness.** New `tests/unit/p3_second_run_test.cc` (plus `tests/unit/p3_second_run_support.h` if it helps). For
   each case: a reference run of each input in its own fresh forked process (one `run_main` call), and the case
   sequence in one forked child (several `run_main` calls in the same process). Each run in its own `mktemp -d`
   directory with the same input basename (plan: "so path text does not confound byte comparison"). Compare exit
   status, captured stdout and stderr, and every generated file byte-for-byte; on a mismatch print the case, the
   run, the file and the first differing offset. Clean up the directories.
3. **The six cases** of plan section 5, all of them: same input twice; A/B/A contamination; failure then success
   (unknown input, a `db_error`, a nested worker `tn::fatal`, each followed by the same valid input); the thread
   matrix (cases 1-3 with `options_processors` 1 and 4, plus no live worker after each call); fresh versus reset
   (`Database::clear()/initialize()` against a fresh `Database`, dense and long records); print/state coverage
   (sequential `.dbs`, Gmsh, Tecplot, VTK, history smoothing, GiD error files, solver fallback announcements, plastic
   warnings, post-force previous velocity, map/MPC caches, negative-seed RNG reinitialization).
4. **Inputs.** Prefer existing suite inputs (`validation-suite/`, small and fast, cite their path). Write new ones
   only where no existing input covers an item of case 6, under `validation-suite/test-2026/second-run/`, each a few
   seconds at most under AGENTS.md limits. Keep the whole test under 5 minutes with 1 job.
5. **Findings.** A mismatch that comes from production state (not from the harness) is a finding: do not fix
   production code; write it in the Log with case, input, file and offset, and mark it `FINDING:` so the
   orchestrator routes it.
6. **Page.** New `ProjectDocs/manual-developer/second_run_matrix.md` (what each case runs, which input covers which
   item of case 6, how to read a failure, how to add a case); README index entry; update the "What P3.1 must
   provide" paragraph of `p3_characterization.md` to point at it.

## Shared pattern (wave 6)

Team A implements `tn::run_main` and the lifecycle closeout (`tn.cc`, `tn_run.cc`, `miscel.cc`, `rotate3d.cc`,
`print_vt.cc`, `hypo.c`, `sysposix.cc`, `run_context.*`) and writes `tests/unit/p3_lifecycle_test.cc`. Team C
converts strings in `db_records.cc`, `calcul_force.cc`, `bounda.cc`, `initia.cc`, `database.cc`.

1. Checks you may run yourself, one job, AGENTS.md limits: `g++ -std=gnu++17 -fsyntax-only -iquote . <file>.cc` on
   each test file. After the orchestrator names a gate report in this Log (after team A's merge), you may compile and
   run unit tests against the objects in `~/dev/tochnog-factory/work/<label>/src` the way `scripts/unit_tests.sh`
   does. Never report a test as passing unless you ran it.
2. Every tochnog run inside the test inherits the `ulimit -v 4000000` of the unit-test run; do not raise it.

## Allowed edit surfaces

tests/unit/p3_second_run_test.cc
tests/unit/p3_second_run_support.h
validation-suite/test-2026/second-run/
ProjectDocs/manual-developer/second_run_matrix.md
ProjectDocs/manual-developer/p3_characterization.md
ProjectDocs/manual-developer/README.md
odd/factory/w6-team-b.md

## Acceptance criteria

- WB1: all six cases of plan section 5 implemented through `tn::run_main`, every item of case 6 covered by a cited
  input.
- WB2: comparisons cover status, stdout, stderr and every file byte-for-byte, with a precise mismatch report.
- WB3: after team A's merge the test passes (or each failure is a logged `FINDING:` routed and resolved); under 5
  minutes; full gate PASS.
- WB4: page, README index and the `p3_characterization.md` pointer present.

## Log

- coder 2026-12-23 07:49 commit 65b1f034: the harness of the matrix,
  `tests/unit/p3_second_run_support.h` (471 lines) and the new input
  `validation-suite/test-2026/second-run/unknown_keyword1.dat` (the unknown
  input of case 3: the parser stops with "Error in data part." and the
  status is 1, measured with the binary of the `integration-w5` gate: rc=1,
  "I don't know what to do with : no_such_keyword_here").
  The harness runs every sequence of runs in one forked child, each run in
  its own directory under a fresh `mkdtemp` root and with the same input
  basename, captures the console output in `stdout.txt` / `stderr.txt`
  inside the run directory, compares the exit status, the console output,
  the error output and every generated file byte for byte (a mismatch names
  the file and the offset of the first differing byte) and counts the
  threads of the child before and after every call (the "no live worker"
  evidence of case 4). A run that ends the process instead of returning a
  status is detected (the child dies, the jobs after it stay empty) and
  reported as a failure. `tn::run_main` is declared with the GNU `weak`
  attribute, so the test links in a build without `tn_run.cc` and then
  prints `SKIP: tn::run_main is not in this build; the embedded entry of
  wave 6 team A is not merged` and ends with zero checks: the unit test
  stage of the gate does not break before the merge of team A.
- coder 2026-12-23 07:49 commit f8c7d22d: the matrix itself,
  `tests/unit/p3_second_run_test.cc` (462 lines): the six cases of plan
  section 5 through `tn::run_main` and nothing else (`initialize()`,
  `top()` and `exit_tn()` are never called). Case 1: the same input twice
  in one process against the same input in a fresh process
  (`p3_output_sequence1.dat`). Case 2: A/B/A with B
  (`control_post_element_force1.dat`, another material law and a post
  force); the test checks that B really differs from A, so the case is not
  vacuous. Case 3: a failure followed by the same valid input, with three
  failure kinds: the unknown input of the commit above, a `db_error`
  (`change_dataitem_short_record_error1.dat`, "Error detected for data
  item : change_dataitem") and a fatal error in a worker
  (`bounda_baseline_correction_error1.dat`, "Error: bounda_baseline_correction
  needs at least 3 time steps", raised inside the parallel element loop of
  `elem.cc`, so with more than one processor it is raised in a worker
  thread); the failure must keep its status and its diagnostics and the
  valid run after it must equal the reference valid run. Case 4: the cases
  1-3 with `options_processors 1` and with `options_processors 4` (the
  input text is rewritten by `p3s::with_processors`; a line with the
  processors keyword is replaced, an input without one gets the keyword
  after its `end_initia` line, the comment block is left alone) and the
  thread count before and after every call. Case 5: two fresh contexts
  against each other, and as a component check (not a run reset) a cleared
  and re-initialized `tn::Database` against a fresh one for the dense
  records `ELEMENT` and `NODE` and the long records `BOUNDA_TIME` and
  `ELEMENT_DISTRIBUTE`, the same component boundary as
  `tests/unit/db_api_test.cc`. Case 6: nine items, each with the suite
  input that covers it: the sequential database, VTK, Gmsh and Tecplot
  prints (`p3_output_sequence1.dat`), the history smoothing
  (`control_print_history_names1.dat`), the GiD error files
  (`elasti_poisson_illegal1.dat`), the solver fallback announcements
  (`pardiso_bicg_fallback1.dat` with `TN_PARDISO_SUPERLU_MB=16`), the
  plastic warnings (`materi_plasti_maximum_iterations_default1.dat`), the
  post-force previous velocity (`control_post_element_force1.dat`), the
  map cache (`control_mesh_map1.dat`), the MPC cache (`geometry_mpc1.dat`)
  and the negative-seed random generator (`cdist_two_records1.dat`).
  The inputs are read from `validation-suite/` when the test runs; the test
  never reads the Git history or a fixed commit.
- coder 2026-12-23 07:49 commit 3276d9e4: the page
  `ProjectDocs/manual-developer/second_run_matrix.md` (the harness, the
  six cases with the input of every item of case 6, how to read a failure,
  how to add a case, the hardcoded parameters), the README index entry and
  the pointer of the paragraph "What P3.1 must provide for a second run in
  the same process" of `p3_characterization.md`.
- coder 2026-12-23 07:49: evidence and what the tester should look at.
  Checks I ran myself (the team file allows the syntax check; the objects of
  a gate are only allowed after the orchestrator names a report in this Log,
  and none is named yet): `g++ -std=gnu++17 -Wall -Wextra -fsyntax-only
  -iquote . tests/unit/p3_second_run_test.cc` passes with no warning. The
  harness was validated end to end in the scratch directory
  (`~/dev/tochnog-factory/scratch/w6-team-b/harness`) with a stub of
  `tn::run_main` and of the database symbols: 181 checks pass and 0 fail;
  with a deliberately contaminated stub (a counter in the output file) the
  matrix reports 25 precise `FAIL` lines, each naming the case, the file
  and the offset of the first differing byte. The stub run is not a run of
  the matrix against Tochnog: the test has NOT been executed against a
  build with `tn::run_main`, because team A's unit is not merged. The
  timings of the inputs, measured with the binary of the `integration-w5`
  gate (one job, `ulimit -v 4000000`): the matrix is 86 runs; the forced
  SuperLU failure takes 0.9 s and the plastic warning input 1.25 s, the
  other inputs 10-30 ms, so the whole matrix is about 15 s, well inside
  the 120 s of `scripts/unit_tests.sh` and the 5 minutes of the unit.
  What the tester should look at: that every item of case 6 is covered by
  the input the page cites, that the three failure kinds of case 3 fail in
  the phase the page says (input phase, data error, worker of the element
  loop), that the report of a mismatch names the case, the run, the file
  and the offset, and that the `FAIL` lines of a build without team A's
  merge are the expected ones (the failure ends the process instead of
  returning its status) and are routed to team A as findings. Note for the
  orchestrator: `validation-suite/test-2026/second-run/` is a new
  subdirectory of the suite and the `.gitignore` of the repository only
  un-ignores the inputs of the first level of `test-2026`, so the new
  input was added with `git add -f`; it is tracked and the gate sees it.
  Risk: none (tests, inputs and documentation only; no production code, no
  contract, no data).
  STATUS: done
- orchestrator 2026-12-23 11:36: team A is merged into `port/integration` (ef4b49cc), and integration is merged into
  this branch (39eb3f9f). `tn::run_main` (tn_run.cc) and the lifecycle are therefore present here. The quick gate
  `w6-team-b-q1` runs now; tester round 1 (DeepSeek v4 pro) follows on its objects. Note for the matrix: the full gate
  honours `odd/factory/accepted-diffs.txt` (L27), and the A tester found that `/proc/self/task` can still list a
  joined thread for a short window (A's F8). Reuse A's retry helper rather than a single read.
- orchestrator 2026-12-23 11:36: the quick gate `w6-team-b-q1` (7433e989) passed: clean build, audit rc=0. Report
  `~/dev/tochnog-factory/reports/w6-team-b-q1.txt`, objects in `~/dev/tochnog-factory/work/w6-team-b-q1/src`. Tester
  round 1 (DeepSeek v4 pro) is next. Build the matrix test against these objects and run it. Review WB1-WB4, and give
  every `FINDING:` line about production code its own entry, so that it can be routed to team A's code. The full gate
  `w6-team-b-f1` runs in parallel on this commit plus this entry.
- orchestrator 2026-12-23 11:40: the full gate `w6-team-b-f1` (798c1a45) FAILED at build, in the unit tests. Every unit
  test passes except `p3_second_run_test`, which fails one check: "FAIL: case 6, the plastic warnings: the second run
  of the sequence is equal to the reference (the console output differs, first difference at offset 414 (647 against
  647 bytes))". Report: `~/dev/tochnog-factory/reports/w6-team-b-f1.txt`. Tester: classify it in your verdict.
  - If the differing bytes are run-dependent, such as a CPU time, the comparison is a test defect.
  - If they are state that leaks from the first run into the second, such as a warning counter or a "printed once"
    flag, it is a production `FINDING:` routed to team A's code.
- tester 2026-12-23 11:52 commit b042a84e: round 1. Built
  `tests/unit/p3_second_run_test.cc` against the objects of the quick gate
  `w6-team-b-q1` (report `~/dev/tochnog-factory/reports/w6-team-b-q1.txt`,
  GATE PASS; 132 objects except `tn.o`, same UT_FLAGS/UT_LIBS as
  `scripts/unit_tests.sh`) and ran it. The matrix first gave 180 pass / 1
  fail, then a re-run gave a different 178 / 3: the failures were flaky
  and every one was a run-dependent byte, not production state. Evidence:
  (1) the console line `CPU time: N s` (Time::CPUtime reports whole
  elapsed seconds) flipped 0/1/2 s between identical runs of
  `p3_output_sequence1.dat`, `pardiso_bicg_fallback1.dat` and
  `materi_plasti_maximum_iterations_default1.dat`, and the `.dbs` record
  `time_calculation` flipped 1/2 s on the plastic input (probed with the
  gate binary); (2) the thread count after a call read `/proc/self/task`
  once and once saw a joined worker still listed for `geometry_mpc1.dat`
  (1 before, 2 after). Neither is a team A defect: the frozen-output gate
  and the team A lifecycle test already normalize these (`filter_stdout`,
  `normalize_text`, `thread_count_settled`). I fixed the harness to mirror
  the gate: `filter_stdout` strips `Tochnog GNU executable:` and
  `CPU time:`, `normalize_text` replaces the `.dbs`
  `time_at_start`/`time_calculation`/`tochnog_version` and the `.frd`
  `1UDATE`/`1UTIME` lines, and `settled_thread_count` re-reads
  `/proc/self/task` (20 x 5 ms). After the fix the matrix passes 181/181
  in ~7 s with one job, 12 consecutive runs rc 0, no warnings. Verdicts:
  WB1 PASS (all six cases through `tn::run_main`, every item of case 6
  covered by a cited input, checked against the page tables); WB2 PASS
  (status, stdout, stderr and every file compared, precise offset report,
  now with the gate's normalization); WB3 PASS after the fix (181/181,
  ~7 s); WB4 PASS (page, README index and `p3_characterization.md` pointer
  present; the stale "team A not merged" status line updated). No
  `FINDING:` about production code: the failures were harness-only and are
  fixed here, nothing routes to team A.
  STATUS: done
- orchestrator 2026-12-23 11:58: tester round 1 (DeepSeek v4 pro, b042a84e) PASS on WB1-WB4. The case 6 failure of
  `w6-team-b-f1` was a harness defect, not production state: the `CPU time:` line flips between whole seconds. The
  harness had other flaky run-dependent bytes too. I spot-checked the normalization: it is line-scoped and matches the
  gate's (`CPU time:`, the executable banner, the `.dbs` time and version records, and `.frd` 1UDATE/1UTIME). Every
  other byte is still compared. There is no `FINDING:` for team A. The tester fixed its own finding, so the full gate
  `w6-team-b-f2`, which runs the matrix in the unit tests, is the independent check of that fix.
  Note e123ebb6: the tester reordered existing Log entries into chronological order. It lost no content (7 lines
  moved).
- orchestrator 2026-12-23 12:13: the full gate `w6-team-b-f2` (3c3ff0dc) passed, with `p3_second_run_test` among the
  unit tests. Build clean; suite 1996 OK; 226/226 runs; audit rc=0; output identical on 2181 inputs; the two rotate3d
  paths are reported as accepted. Team B is done; it merges into `port/integration`. Rounds: coder 1 (MiniMax M3);
  tester 1 (DeepSeek v4 pro), which found and fixed the harness's run-dependent bytes; full gates 2 (f1 FAIL on that
  harness defect, f2 PASS).
