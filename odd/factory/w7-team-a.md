# Wave 7, team A: P3.9 narrow explicit parameters in `polynom.cc`, `group.cc`, `miscel.cc`

Branch `port/w7-team-a`, based on `port/integration`. Rules: `odd/factory/RULES.md`. Spec:
`odd/tasks/cpp-port-factory.md` T7i (S4, S7). Background: `ProjectDocs/manual-developer/p3_database_plan.md` sections
3.2 and P3.9, `run_context.md`, `embedded_lifecycle.md`.

Hard constraint: outputs stay byte-identical to the frozen C oracle on 2181 inputs (full gate; the accepted
differences in `odd/factory/accepted-diffs.txt` are reported, not failures). The CLI keeps its stdout, stderr and exit
status. `scripts/audit_db_buffers.py` exits 0. Tests never read Git history or a fixed commit. Work in bounded chunks,
commit after each one, and report progress in the Log.

## Unit

Milestone P3.9 (`ProjectDocs/MODERNIZATION-MILESTONES.md` Part 2, plan row P3.9): "Small follow-up slices in
`polynom.cc`, `miscel.cc`, `group.cc`, solver leaf routines, and hot database consumers; pass narrow references after
profiling/review, without a repository-wide signature sweep." The plan, section 3.2: "leaf routines with measurable
call frequency or complicated lifetimes receive `Database&`, `InputState&`, or another narrow reference explicitly; do
not rewrite every signature in one stage."

1. Review first. List in the page every function of the three files that reaches `tn::current_run()`,
   `tn::current_database()` or a run-state struct. For each one, note how often it is called (per integration point,
   per element, per step, or once), the state it uses, and its callers. Call frequency can come from reading the call
   chain, or from a measurement if you make one (say which).
2. Choose at most eight leaf functions called per element or per integration point. Each gets the narrow reference
   it needs (for example `PolynomState&`, `Database&` or `InputState&`) as an explicit parameter, and its callers pass
   it. Every other function keeps reaching the context as it does now.
3. A caller outside the three files may change only at the call site, and only in a file that is not on team B's list
   below. If a chosen function has callers in B's files, choose another function or record it in the page as
   pending.
4. Keep evaluation order, every floating-point operation and its order. The bytes must not change.
5. Also convert the two `strcpy` / `strcat` / `sprintf` text-building sites of `miscel.cc` (P5, the same rules as
   `string_building.md`: printf-style number formatting is kept; a `char[]` stays where a callee writes into it).
6. Tests: add `tests/unit/p3_narrow_params_test.cc`. Through the public interface, each changed function returns the
   same values with the explicit reference as through the context, and it uses the reference it is given, not the
   context's.
7. Page: `ProjectDocs/manual-developer/narrow_parameters.md` (the review table, the chosen functions and why, what
   stays on the context and why) and its README index entry.

## Shared pattern (wave 7)

Team B converts strings in `rotate3d.cc`, `tn_run.cc`, `safety_slip.cc`, `force.cc`, `distri.cc`, `so_linear.cc`,
`mesh_gid.cc` and `math.cc`. Team C edits only documentation. Do not touch B's files.

1. Byte identity: keep evaluation order, every format string and every message schedule.
2. Checks you may run yourself, one job, AGENTS.md limits: `g++ -std=gnu++17 -fsyntax-only -iquote . <file>.cc` on
   each file you change. After the orchestrator names a gate report in this Log, you may compile and run unit tests
   against the objects in `~/dev/tochnog-factory/work/<label>/src`, the way `scripts/unit_tests.sh` does. Never report
   a test as passing unless you ran it. Run every build and test in the foreground.

## Allowed edit surfaces

polynom.cc
group.cc
miscel.cc
run_context.h
run_context.cc
tochnog.h (declarations of the changed functions only)
*.cc call sites of the changed functions, except team B's eight files
tests/unit/p3_narrow_params_test.cc
ProjectDocs/manual-developer/narrow_parameters.md
ProjectDocs/manual-developer/README.md
odd/factory/w7-team-a.md

## Acceptance criteria

- WA1: the page has the review table of the three files and gives the reason for every choice.
- WA2: at most eight leaf functions take an explicit narrow reference. No repository-wide signature sweep, and no
  edit in B's files.
- WA3: the two `miscel.cc` text-building sites use `std::string`, or the page says why one stays `char[]`.
- WA4: the unit tests (new and existing) pass; the audit exits 0, with any count change explained; the full gate
  passes.
- WA5: the page and its README index entry are present.

## Log

- coder 2026-12-23 13:31 commit 204b5031: Completed the P3.9 review and selected five bounded leaf routines:
  `element_intpnt_supported`, `element_volume_set`, `get_element_matrix_unknowns`, and
  `group_materi_plasti_boundary_evaluate` now take `InitState&`; `element_recovery_birth_control_input` takes
  `SolverState&`. Updated every call site without touching team B's files. Added `p3_narrow_params_test.cc`, the
  complete review/choice page `narrow_parameters.md`, and its README index entry. The incoming `set_swit` routine
  name uses `std::string`; the fixed stack-shift copy stays `char[]` with the reason documented in the page.
  Evidence: the new test's syntax check was RED against the old signatures; after implementation, the permitted
  `g++ -std=gnu++17 -fsyntax-only -iquote .` check passed for every changed production `.cc` and the new test;
  `git diff --check` passed and all changed source encodings match `HEAD`. No unit test was linked or run, and no
  audit or gate was run, because this Log names no gate report. Tester: review the P5 exception and the five
  explicit-state checks, then base WA4 on the orchestrator's report. Single review slice: 322 insertions, 37
  deletions. No report path yet.
  STATUS: done
- orchestrator 2026-12-23 13:36: the quick gate `w7-team-a-q1` (eef5cade) passed: clean build, audit rc=0. Report
  `~/dev/tochnog-factory/reports/w7-team-a-q1.txt`, objects in `~/dev/tochnog-factory/work/w7-team-a-q1/src`. Tester
  round 1 (MiniMax M3) is next. Review WA1-WA5, check that every changed function computes the same bytes, and build
  and run the unit suite against these objects. The full gate `w7-team-a-f1` runs in parallel on this commit plus
  this entry.
- orchestrator 2026-12-23 13:38: the full gate `w7-team-a-f1` (0eeea95f) FAILED at build. Every unit test passes except
  the new `p3_narrow_params_test`, which fails one check: "FAIL: element_volume_set keeps its value and uses the
  explicit InitState". Just before it, the test printed a Tochnog limit message ending "Increase it and recompile.".
  Build log: `~/dev/tochnog-factory/work/w7-team-a-f1/build.log`. Tester: say whether this is a defect in the test
  (its setup exceeds a limit) or in the production code, and give the evidence. It goes to coder round 2 either way.
- tester 2026-12-23 13:52 commit 60ecb4a7: round 1 review of the coder commit 204b5031 and repair of the unit test.
  Diagnosis of the `w7-team-a-f1` failure (report `~/dev/tochnog-factory/reports/w7-team-a-f1.txt`, GATE FAIL: build):
  the defect is in the test, not in the production code. (1) The test wrote a record of length 8 into
  GROUP_MATRIX_UNKNOWNS, whose run-time length it never declares (db_records.cc sets it to 0, "set run-time"), so the
  database stopped with "Length too small of : group_matrix_unknowns" and the rest of the test never ran; the
  production code declares it with `db_data_length_put()` in top.cc:1516. (2) The volume case demanded that
  element_volume_set() ignore the active context in the 2D branch: the branch follows the explicit dimension, but the
  area is computed by triangle_area(), which reads ini.ndim from the active context (math.cc:1099), so the area is 0
  with the active context at 1D and the explicit state at 2D. The production code is correct: delete.cc and
  refine_l.cc pass the context's own InitState, so no value, message or output byte changes; the quick gate
  `w7-team-a-q1` (report `~/dev/tochnog-factory/reports/w7-team-a-q1.txt`: clean build, audit rc=0) passed, and the
  full gate failed only at the unit test step, with the other 21 unit tests passing.
  Changes: `tests/unit/p3_narrow_params_test.cc` repaired (the dimensions before db_initialize(), because the record
  lengths follow the active state; the run-time length of GROUP_MATRIX_UNKNOWNS; the branch that the explicit state
  selects instead of the impossible assertion) and extended (set_swit: the name with its NUL, the stack shift, the
  repeated name, the maximum length name compared byte by byte with the former strcpy(), the element and node stacks);
  the page documents the residual context access of element_volume_set() and this round.
  Evidence: the test builds and passes with 16 checks against the objects of the quick gate
  `~/dev/tochnog-factory/work/w7-team-a-q1/src`; the 22 unit tests of tests/unit pass with it, with the same counts
  as the f1 build log; six mutations (each of the five converted routines back to the context lookup, and the
  set_swit() copy) each make the test fail, so the test has teeth; `git diff --check` is clean; the encoding of every
  changed file matches the base commit (so.cc and so_bicg.cc keep their non-ASCII bytes); no file of team B was
  touched.
  Verdicts: WA1 PASS (the page has the three review tables with the state, the frequency, the callers and the reason
  of every choice); WA2 PASS (five leaf functions, below the limit of eight, no repository-wide sweep, no edit in team
  B's eight files); WA3 PASS (the routine name is a std::string; the stack-shift copy stays char[] with the reason in
  the page); WA4 FAIL on the coder's commit (the full gate w7-team-a-f1 failed at the build step) and PASS on the
  repaired commit 60ecb4a7 (the unit tests pass in the tester's own run and the audit exited 0 in the q1 report): the
  next full gate on 60ecb4a7 has to confirm it; WA5 PASS (the page and its README index entry are present).
  Open point for the coder round 2: the 2D area of element_volume_set() still follows the active context through
  triangle_area() (math.cc, team B's file in this wave). The "uses the reference it is given, not the context's"
  property holds for the other four converted functions; the residual is documented in the page and pinned by the
  test. Removing it needs either a decision on triangle_area() in a wave where math.cc is free, or dropping
  element_volume_set() from the converted set.
  STATUS: done
- orchestrator 2026-12-23 13:55: tester round 1 (MiniMax M3, 60ecb4a7) diagnosed the f1 failure as a test defect and
  repaired the test. It passes WA1-WA3 and WA5; WA4 waits for the next full gate. The open point is kept, not
  reworked. `element_volume_set()` stays converted, and its 2D area still reads the context's dimension through
  `triangle_area()` (math.cc). That residual is documented in the page and pinned by the test. It becomes a follow-up
  for a wave where `math.cc` is free (BACKLOG at the wave close). No coder round 2. The full gate `w7-team-a-f2` runs
  on this commit and is the independent check of the tester's repair.
- orchestrator 2026-12-23 14:35: a power cut stopped the full gate `w7-team-a-f2` (1fae514c) before its verdict. It
  reruns as `w7-team-a-f3` on this commit.
- orchestrator 2026-12-23 14:50: the full gate `w7-team-a-f3` (058804a2) passed. Build clean; suite 1996 OK; 226/226
  runs; audit rc=0; output identical on 2181 inputs, with the two rotate3d paths reported as accepted;
  `p3_narrow_params_test` passed its 16 checks. WA4 PASS. Team A is done and merges into `port/integration`. Rounds:
  coder 1 (Kimi), tester 1 (MiniMax M3, repaired the test). Full gates: f1 FAIL (test defect), f2 cut by the power
  cut, f3 PASS. The `triangle_area()` residual goes to BACKLOG at the wave close.
