# Wave 4, team D: P3.7 print and error-snapshot state

Branch `port/w4-team-d`, based on `port/integration`. Rules: `odd/factory/RULES.md`. Spec:
`odd/tasks/cpp-port-factory.md` T7f (S4, S7); plan: `ProjectDocs/manual-developer/p3_database_plan.md` (read
sections 1, 2, 3, 4, 6 and the row of your stage). Line numbers in the plan predate waves 2-3: locate code by name.
Background from wave 3: `ProjectDocs/manual-developer/run_context.md` (P3.1) and `database_storage.md` (P3.2).

Hard constraint: outputs stay byte-identical to the frozen C oracle on 2181 inputs (full gate), the CLI keeps its
stdout, stderr and exit status, `scripts/audit_db_buffers.py` exits 0 with unchanged counts. Tests never read Git
history or a fixed commit. Work in bounded chunks, commit after each, report progress in the Log.

## Unit

Stage P3.7 (plan 2.4): print counters, windows and options move into `tn::PrintState` in the new header
`print_state.h`, context member `print` (sub-structs per print module are welcome inside it).

1. Sources: sequence counters and time/print flags of `print_beam_force_moment.cc`, `print_db.cc`, `print_dl.cc`,
   `print_fr.cc` (also `frd_yes_*`), `print_gm.cc`, `print_hi.cc` (also `smooth_buf`, `smooth_count`, `smooth_n`,
   `smooth_buf_init`, ring-buffer order unchanged), `print_interface_stress.cc`, `print_te.cc`, `print_vt.cc`;
   the `gid_*` option block of `print_gi.cc` (values that never survive one print become a per-print RAII object
   instead); `data.cc` `print_mesh_dof_done` ONLY (`clone_map` belongs to team C); `miscel.cc`
   `print_gid_error_file`, `print_gid_error_db_ready`.
2. `print_db.cc` `intpnt_set_active` becomes an RAII guard that restores the flag on every exit path.
3. `print_dx.cc` `field_names` and `print_node.cc` `base`, `vind`: automatic locals when no value is observed after
   the call returns (prove it in the page), otherwise state members.
4. **Exit handler.** `exit_gid_error_handler` / `exit_gid_error_print` in `miscel.cc` run from glibc `on_exit`,
   after `main`. On the CLI `std::exit` path the context is still alive; on `main`'s `return error.status` path
   it is already destroyed. The handler must reach print and database state only through `tn::active_run()` and
   do nothing when it is null. Check that the CLI error-stop GiD files stay byte-identical (the suite has error-stop
   cases; the full gate compares them).
5. The 8 remaining `strcpy` calls listed in `ProjectDocs/manual-developer/string_building.md` (print state, left by
   wave 3 P5) become `std::string` or `tn::capped` / `tn::format` where the state moves; update that page.
6. Tests: new `tests/unit/print_state_test.cc` (shared pattern item 8), plus: the `intpnt_set_active` guard
   restores the flag after an early return.
7. Page `ProjectDocs/manual-developer/print_state.md` (inventory: moved, deferred with reason) and README index.

## Shared pattern (all four wave 4 teams)

You cannot see the other three teams, which work in parallel on disjoint files with this same pattern. The
orchestrator merges the four units.

1. Run state moves into one struct declared in a new header of your unit (named below), inside `namespace tn`.
   Copy every initializer verbatim from the current definition: a static zero becomes an explicit `= 0` / `{}`,
   non-zero defaults such as `-YES` or precision 12 stay as written. Member initializers only: no constructor
   logic, no `reset()`.
2. `run_context.h`: add exactly one `#include` of your header and one member line to `struct RunContext`, nothing
   else there (team A also adds the database member). The other teams add their own line at the same place; the
   orchestrator resolves that merge conflict.
3. Code reaches the state through `tn::current_run().<member>`. In functions with loops, take
   `auto &st = tn::current_run().<member>;` once at function entry. Never bind a file-scope or `static` reference or
   pointer to context state at static-initialization time: it would outlive the run (team A removes exactly this
   pattern from `database.cc`).
4. Function-local `static` run flags (`warned`, `announced`, `done`, counters, first-call switches) move too.
   Immutable tables (`const` / `constexpr`, never written after initialization) stay where they are.
   `thread_local` per-worker scratch is NOT in this wave (stage P3.5 goes to wave 5): leave it untouched.
5. A moved global that is declared `extern` in `tochnog.h` and used by a file outside your allowed surfaces stays
   where it is: list it in your page as "deferred: consumers outside the unit". Never edit files outside your
   surfaces to chase consumers.
6. Workers: since P3.1 the pool installs the run context on every worker for the duration of a dispatch, so
   `tn::current_run()` works inside parallel loops. `tn::current_run()` is fatal when no context is active; unit
   tests that exercise moved state create a local `tn::RunContext` and install a `tn::RunScope`.
7. Byte identity: keep evaluation order, the order of calls that consume shared state, and every message schedule
   (a once-per-run warning still prints exactly once per run).
8. Unit test (new file named below, auto-discovered by `scripts/unit_tests.sh`): a fresh `RunContext` holds the
   documented defaults, and two fresh contexts are independent (changing one leaves the other at its defaults).
9. Checks you may run yourself, one job, AGENTS.md limits: `g++ -std=gnu++17 -fsyntax-only -iquote . <file>.cc`
   on each file you change (it does not see `#ifdef TN_*` branches; the gate is authoritative). After the
   orchestrator names a gate report in this Log, you may compile and run your unit tests against the objects in
   `~/dev/tochnog-factory/work/<label>/src` the way `scripts/unit_tests.sh` does. Never report a test as passing
   unless you ran it.

## Allowed edit surfaces

print_*.cc
print_state.h
data.cc (print_mesh_dof_done only)
miscel.cc (print_gid_error_* and the GiD exit handler only)
run_context.h (one include and one member line)
tochnog.h (declarations of the state you move only; never the record enum)
tests/unit/print_state_test.cc
ProjectDocs/manual-developer/print_state.md
ProjectDocs/manual-developer/string_building.md
ProjectDocs/manual-developer/README.md
odd/factory/w4-team-d.md

## Acceptance criteria

- WD1: the listed state lives in `tn::PrintState`, or each remaining item is listed as deferred with its reason.
- WD2: `intpnt_set_active` restored on every exit path; the exit handler reaches state only through
  `tn::active_run()`.
- WD3: the 8 wave 3 `strcpy` calls resolved or each justified in `string_building.md`.
- WD4: unit tests pass; audit exits 0 with unchanged counts; full gate PASS (includes error-stop GiD files).
- WD5: pages and README index present.

## Log


- orchestrator 2026-12-22: coder round 1 stopped at 19:05 because the Alibaba token plan quota ran out (provider
  error, not a code problem). Its uncommitted edits are still in this worktree: review them (`git status`, `git diff`),
  keep what is right and finish the whole unit. New coder model for round 2.
  STATUS: handed to coder
- coder 2026-12-22 19:22 commit df8a9fa9: completed P3.7 after auditing the interrupted round-1 edits. Moved the listed
  counters, FRD/Gmsh/Tecplot flags, history ring buffers, GiD options, print_mesh_dof_done and print_gid_error_file
  into tn::PrintState; made DX field_names and node base/vind automatic strings; added IntpntSetActiveGuard,
  GiDOptionsScope and active_run() exit-handler guards; resolved all 8 deferred strcpy calls. Added
  tests/unit/print_state_test.cc and print_state.md, updated string_building.md and the developer README.
  print_gid_error_db_ready is deferred because input.cc sets it outside the allowed surfaces. Evidence: all 16
  authorized g++ -fsyntax-only checks passed, including the new test; legacy print string-copy search has no matches;
  allowed-surface and source-encoding audits passed (print_g6.cc remains ISO-8859 with its original bytes). The Log
  names no gate report, so the unit test was not linked or run and no gate/audit result is claimed. Tester: focus on
  smoothing order, GiD normal/exception cleanup, early-return guard restoration, no-context exit handling and
  error-stop GiD bytes. Slice boundary: df8a9fa9 is the single cohesive P3.7 implementation + tests + docs commit
  (717 insertions, 241 deletions); the following commit is this Log entry only.
  STATUS: done

- orchestrator 2026-12-22: quick gate `w4-team-d-q1` PASS on 3f5464f4 (clean build; audit rc 0 with unchanged counts
  "REVIEW 20, ok 3501, skip 662, unresolved 277"). Report: ~/dev/tochnog-factory/reports/w4-team-d-q1.txt. Quick skips
  suite and unit tests; the full gate runs them, including the error-stop GiD files. Tester round 1: review WD1-WD5 on
  `port/integration..HEAD`; you may compile and run the unit tests against the gate objects in
  ~/dev/tochnog-factory/work/w4-team-d-q1/src as scripts/unit_tests.sh does (one job, AGENTS.md limits, scratch under
  ~/dev/tochnog-factory/scratch/w4-team-d).
  STATUS: handed to tester

- tester 2026-12-22 19:31 commit (this entry): independent review of df8a9fa9 (22 files, all within allowed surfaces) plus the
  run of tests/unit/print_state_test.cc against the w4-team-d-q1 gate objects. Findings: (1) no dangling reference to
  the removed `gid_*`/`print_gid_error_file`/`frd_yes_*`/sequence globals anywhere in the tree; (2) encoding preserved
  (print_g6.cc still ISO-8859 with identical non-ASCII bytes, miscel.cc UTF-8 before and after); (3) `grep -nE
  'strcpy|strcat|strncpy|sprintf|snprintf' print*.cc` has no matches, so the 8 wave-3 copies are resolved; (4)
  print_dx `field_names` and print_node `base`/`vind` are automatic with `nfield`/`nfiles` reset to 0 every call and no
  read above that count, so no value survives the call (claim in print_state.md verified); (5) IntpntSetActiveGuard
  restores on early return/exception/preexisting value and the exit handler reaches state only through
  tn::active_run() (null-checked); (6) GiD options get/free pairing holds (GiDOptionsScope created before the only
  print_gid_options_get at print_g6.cc:162, explicit free at :713, no return in between, free is idempotent); (7)
  remaining static state in the moved print files is functions only; data.cc `clone_map` correctly left to team C.
  Ran the unit test the way scripts/unit_tests.sh does: compiled with the gate UT_FLAGS and linked against the 131
  gate objects + UT_LIBS, ran under ulimit -v 4000000 / timeout 120 in ~/dev/tochnog-factory/scratch/w4-team-d:
  "print_state_test: 4148 passed, 0 failed", rc 0. No additional test was needed: the coder's test already pins the
  fresh-context defaults, two-context independence, guard restoration and the no-context exit-handler no-op. Verdicts:
  WD1 PASS, WD2 PASS, WD3 PASS, WD5 PASS; WD4 PENDING on the full gate only — its unit-test and audit parts are
  verified (test run by me 4148/0 rc 0; audit rc 0 in w4-team-d-q1). The full gate (suite, unit tests and byte
  identity incl. error-stop GiD files) runs after this verdict.
  STATUS: done

- orchestrator 2026-12-22: tester verdict WD1-WD3, WD5 PASS; full gate `w4-team-d-f1` queued on this commit.
  STATUS: handed to orchestrator (full gate)

- orchestrator 2026-12-22: full gate deferred. Team B tester found that the P3.0 in-process tests
  (`p3_input_define_test`, `p3_solver_fallback_test`) fail on a single wave 4 branch with "no active run context";
  team A installs the RunScope in those tests. Order: A full gate and merge first, then `port/integration` is merged
  into this branch and its full gate runs on that merge.
  STATUS: waiting for team A merge

- orchestrator 2026-12-22: merged `port/integration` (team A, aa70dc0e) into this branch; the only conflict was
  `run_context.h`, resolved by keeping the database and input members first and this unit's member after them.
  Full gate `w4-team-d-f1` queued on this merge.
  STATUS: handed to orchestrator (full gate)

- orchestrator 2026-12-22: full gate `w4-team-d-f1` PASS on 1e64465f (suite, unit tests and error-stop GiD files pass;
  output identical on 2181 inputs). Report: ~/dev/tochnog-factory/reports/w4-team-d-f1.txt. WD4 PASS. Merged into
  `port/integration`.
  STATUS: merged
