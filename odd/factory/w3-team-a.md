# Wave 3, team A: P3.0 characterization harness

Branch `port/w3-team-a`, based on `port/integration`. Rules: `odd/factory/RULES.md`. Spec:
`odd/tasks/cpp-port-factory.md` T7e (S4, S7); plan: `ProjectDocs/manual-developer/p3_database_plan.md` (read sections 1, 3, 4, 6 and the row of your stage).
Line numbers in the plan were taken before wave 2 moved the record table out of `database.cc` (now
`db_records.cc`); locate code by name, not by line.

Hard constraint for every stage: outputs stay byte-identical to the frozen C oracle on 2181 inputs (full gate),
the CLI keeps its stdout, stderr and exit status, `scripts/audit_db_buffers.py` exits 0. Tests never read Git
history or a fixed commit. Work in bounded chunks, commit after each, report progress in the Log.

## Unit

Stage P3.0 of the plan: pin the current behaviour before any state moves. No production code changes.

1. Unit tests in `tests/unit/` (each file is a standalone program compiled against the build objects, see
   `scripts/unit_tests.sh` and the existing tests for the pattern) that pin, through the public free API:
   include/define parsing (nested defines, arithmetic, conditionals), the RNG sequence of `math.cc` (a known
   sequence from a fixed seed, and negative-seed reinitialization), solver fallback announcement, and nested worker
   failure behaviour (status and diagnostics; reuse `tests/unit/error_path_test.cc` patterns).
2. Validation-suite cases in `validation-suite/test-2026/` registered in `scripts/build_safe.sh` (follow the
   existing registration pattern) that pin first-run `.dbs` content and output sequence file names (sequential
   `.dbs`, VTK or Gmsh numbering starting at zero) for small inputs.
3. A small in-process lifecycle driver is OPTIONAL here: only if it needs no production change. Otherwise describe in
   the developer page what P3.1 must provide for it.
4. Developer page `ProjectDocs/manual-developer/p3_characterization.md` (what is pinned, where, how to add a case)
   plus the README index entry. Update the plan's P3.0 row status only by a one-line note in your page, not by
   editing the plan.

## Allowed edit surfaces

tests/unit/p3_*.cc
validation-suite/test-2026/p3_*
scripts/build_safe.sh (suite registration of your new cases only)
ProjectDocs/manual-developer/p3_characterization.md
ProjectDocs/manual-developer/README.md
odd/factory/w3-team-a.md

## Acceptance criteria

- WA1: each pinned behaviour of item 1 has a unit test that passes on the unmodified code.
- WA2: new suite cases pass in `scripts/build_safe.sh` and are registered.
- WA3: no production source file changed (`git diff --stat port/integration` lists only allowed surfaces).
- WA4: full gate PASS.
- WA5: developer page and README index present.

## Log
- coder 2026-12-22 16:06 (progress, no commit yet): four unit tests written in `tests/unit/`
  (`p3_math_rng_test.cc`: ran1 sequence of seed -5, negative reseed, cached normal value across reseeds;
  `p3_input_define_test.cc`: in-process `input()` in a forked child, nested arithmetic, define expansion,
  start_if / start_if_not, include, print_define / print_arithmetic echoes, define-inside-define error;
  `p3_solver_fallback_test.cc`: in-process first run (initialize/input/top/exit_tn) of a 1D bar and of the
  `pardiso_bicg_fallback1` block under TN_PARDISO_SUPERLU_MB=16, announcements exactly once, .dbs files
  byte-compared with the CLI binary of the build when present; `p3_worker_failure_test.cc`: nested worker
  failure, status 23 and 0, diagnostics through the sink, lock released, CLI exit status, nested range).
  They compile (syntax check only: no build objects in this worktree, the gate runs them). Remaining: suite
  cases `p3_dbs_*`/`p3_output_sequence*` with registration, developer page, README index, commits. Estimate: 1-2 h.
- coder 2026-12-22 16:12 commit a6bb25b8: P3.0 unit complete on the coder side. Commits: 6cf20740 (four unit tests
  `tests/unit/p3_*.cc`: RNG sequence, in-process `input()` define/arithmetic/conditional/include, in-process first run with
  the -matrix_pardiso announcements and the forced SuperLU fallback, nested worker failure), 1766dde4 (suite cases
  `p3_output_sequence1.dat`, `p3_dbs_first_run1.dat` registered with `pv_case` in `scripts/build_safe.sh`), a6bb25b8
  (developer page `ProjectDocs/manual-developer/p3_characterization.md`, README index, cleanup of the temporary
  directories). No production file changed (`git diff --stat port/integration` lists only allowed surfaces). No gate
  report is named in this Log yet; the unit tests were syntax-checked only (no build objects in this worktree), so
  the quick gate is the first execution of the new unit tests. Tester: look at the exact echo strings of
  `p3_input_define_test.cc` (define_echo / arithmetic_echo), the in-process driver of
  `p3_solver_fallback_test.cc` (fork + chdir + initialize/input/top/exit_tn, forced fallback with
  TN_PARDISO_SUPERLU_MB=16), the sink-write order in `p3_worker_failure_test.cc`, and the `ls`/awk conditions of
  the two pv_case registrations (file counts assumed from the C99/C146 cases: two steps -> _0000 and _0001).
  STATUS: done

- orchestrator 2026-12-22 commit f97f4bad: tests-only unit, so the quick gate (which skips suite and unit tests)
  proves nothing here; full gate `w3-team-a-f1` queued directly. The tester starts after its report.
  STATUS: queued for full gate

- orchestrator 2026-12-22 commit (this entry): full gate `w3-team-a-f1` FAIL at build: the production build and
  link are OK, but three of the new unit tests fail on the unmodified code (report
  ~/dev/tochnog-factory/reports/w3-team-a-f1.txt, full log ~/dev/tochnog-factory/work/w3-team-a-f1/build.log, lines
  12-31): `p3_input_define_test` 2 failed ("print_arithmetic echoed dt 6, dt2 2, dt3 2 (got: " and "the nested define
  error names the define (got: " - empty captured output); `p3_solver_fallback_test` 1 failed ("the in-process run
  and the CLI run write byte-identical .dbs files"); `p3_worker_failure_test` hung and was killed by the 120 s alarm
  (rc 142) after "the nested dispatch was not handed to other workers" twice. A characterization test must pass on
  the unmodified code: the expectation or the capture method is wrong, not the program. Coder round 2: fix these
  three tests (capture where the program really writes; no hang, bounded waits only). You MUST now compile and run
  them yourself before committing: the gate objects of this exact build are in
  ~/dev/tochnog-factory/work/w3-team-a-f1/src (*.o, built from your commit); compile each test as
  scripts/unit_tests.sh does (g++ -std=gnu++17 -iquote <src> test.cc + all *.o except tn.o + the same libs; see
  build.log for UT_FLAGS/UT_LIBS or reuse scripts/unit_tests.sh with REPO_DIR pointing there by copying your test in a
  scratch copy). One job, `ulimit -v 4000000`, `timeout 120`, `LC_ALL=C`, scratch under ~/dev/tochnog-factory/scratch/w3-team-a.
  Report the observed pass lines in the Log.
  STATUS: fail: WA1, WA4
- coder 2026-12-22 16:36 commit (this entry): coder round 2, fixed the three unit tests named in the `w3-team-a-f1`
  report (FAIL was in the tests, not in the program). Commit b37feb05: `p3_input_define_test` pins the real echo of
  `print_arithmetic` (one word per line, written before the define block) and the real error text
  `Error detected for define: : nproc` (two-string `pri()` adds its own `: `); `p3_solver_fallback_test` resolves the
  CLI binary with `realpath` before the child changes directory (it was `build/tochnog` relative to a temp dir, so
  `execl` failed with status 122) and purges the CLI directory only after the comparison; `p3_worker_failure_test`
  counts the nested routine runs instead of the outer ones (the outer dispatch runs in both workers by design) and
  forks the command-line child before the first dispatch (the worker pool is process-lifetime and not inherited by a
  forked child, which was the hang). Developer page updated with the exact texts and the two limits of the test
  process. Evidence: compiled and run against the gate objects of `~/dev/tochnog-factory/work/w3-team-a-f1/src` as
  `scripts/unit_tests.sh` does (g++ -std=gnu++17 -iquote src, all *.o except tn.o, same libs; one job, `ulimit -v
  4000000`, `timeout 120`, `LC_ALL=C`): `p3_math_rng_test: 18 passed, 0 failed`, `p3_input_define_test: 15 passed, 0
  failed`, `p3_solver_fallback_test: 9 passed, 0 failed` (CLI comparison executed, not SKIP), `p3_worker_failure_test:
  15 passed, 0 failed` (three runs each, no temp directory left), `error_path_test: passed`. No production file
  changed. Tester: the latest gate report named in this Log is `~/dev/tochnog-factory/reports/w3-team-a-f1.txt`
  (FAIL on the pre-fix tests); the next full gate is the one that counts for WA1/WA4. Builder: not needed unless
  that gate fails.
  STATUS: done

- orchestrator 2026-12-22 commit 09986fa8: coder round 2 reviewed (fixes are in the tests only). Tester round 1: review WA1-WA5 on `port/integration..HEAD`; you may run the tests against the gate objects of ~/dev/tochnog-factory/work/w3-team-a-f1/src as the coder did (one job, AGENTS.md limits, scratch under ~/dev/tochnog-factory/scratch/w3-team-a). The full gate `w3-team-a-f2` runs after your verdict.
  STATUS: handed to tester
- tester 2026-12-22 16:47 commit (this entry): reviewed the complete unit from merge-base `4744adbc` and the coder's f1 fixes; added the missing false-branch coverage for `start_if` / `start_if_not`, corrected the new suite registrations, and updated the developer page. The suite fixes pin current behavior: `p3_output_sequence1` leaves an empty `tn.tmp`; file manifests are sorted under `LC_ALL=C`; final `.dbs` record checks accept their actual whitespace; `p3_dbs_first_run1` now gives both nodes `bounda_time`, so its rigid-body assertion really tests `disx=t` at both nodes. Independently compiled the current tests against the unmodified production objects of `~/dev/tochnog-factory/work/w3-team-a-f1/src` and ran each with one job, `LC_ALL=C`, `ulimit -v 4000000` and `timeout 120`: `p3_math_rng_test` 18/0, `p3_input_define_test` 17/0, `p3_solver_fallback_test` 9/0 (including the CLI byte comparison), `p3_worker_failure_test` 15/0. Fresh isolated CLI runs of both new suite inputs returned 0 and both exact registered conditions returned 0. `bash -n scripts/build_safe.sh`, `git diff --check` and encoding checks pass. Verdict: **WA1 PASS** (59 focused assertions, no failures); **WA2 PASS** (both cases registered, run and their conditions pass; the complete script run remains part of WA4); **WA3 PASS** (the authored diff from merge-base contains only allowed surfaces; the raw two-dot diff against the newer `port/integration` `196c6d82` also shows Team B's P3.1 changes in reverse because that base advanced, not because this unit edited production code); **WA4 FAIL** (the latest report named in this Log is still `~/dev/tochnog-factory/reports/w3-team-a-f1.txt`, the pre-fix build/unit failure; no report for the fixed tests is named, so `w3-team-a-f2` is required); **WA5 PASS** (developer page and README index present, updated for the tested behavior).
  STATUS: fail: WA4 (latest named gate report w3-team-a-f1 predates the fixes; w3-team-a-f2 required)

- orchestrator 2026-12-22 commit f1d333e7: tester PASS on WA1, WA2, WA3, WA5. Full gate `w3-team-a-f2` queued on this commit.
  STATUS: queued for full gate

- orchestrator 2026-12-22: full gate `w3-team-a-f2` PASS (new unit tests and suite cases run, audit 0, byte-identical on 2181 inputs). Merging into port/integration.
  STATUS: done
