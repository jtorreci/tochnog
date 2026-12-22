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
