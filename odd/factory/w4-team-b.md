# Wave 4, team B: P3.6 solver and derived-cache state

Branch `port/w4-team-b`, based on `port/integration`. Rules: `odd/factory/RULES.md`. Spec:
`odd/tasks/cpp-port-factory.md` T7f (S4, S7); plan: `ProjectDocs/manual-developer/p3_database_plan.md` (read
sections 1, 2, 3, 4, 6 and the row of your stage). Line numbers in the plan predate waves 2-3: locate code by name.
Background from wave 3: `ProjectDocs/manual-developer/run_context.md` (P3.1) and `database_storage.md` (P3.2).

Hard constraint: outputs stay byte-identical to the frozen C oracle on 2181 inputs (full gate), the CLI keeps its
stdout, stderr and exit status, `scripts/audit_db_buffers.py` exits 0 with unchanged counts. Tests never read Git
history or a fixed commit. Work in bounded chunks, commit after each, report progress in the Log.

## Unit

Stage P3.6 (plan 2.3 and the solver rows of 2.4): run state of the solver and the derived caches moves into
`tn::SolverState` in the new header `solver_state.h`, context member `solver` (sub-structs per source file are
welcome inside it).

1. Sources: `so.cc` (`solve_solution`, the zero-diagonal bookkeeping, the sticky `*_failed` fallback flags, solver
   `warned_*` / `announced`), `so_bicg.cc` (iterative system arrays and per-thread backing arrays indexed by worker,
   breakdown diagnostics, the CSR cache), `so_linear.cc` (`ss_state` with SuiteSparse patterns, factorization
   handles and `cholmod_rejected`; `warned_*` and `announced`), `mpc.cc` (tie arrays and capacities,
   `mpc_applied`, `mpc_value_applied`, `mpc_tie_solve_nlocal`, `done`), `map.cc` (`map_cache_*`, `conv_ip_rules`),
   `group.cc` (`control_input_birth_*`, `dependency_time_*`, `group_data_frozen*`), `rotate3d.cc` (`rotate3d_*`,
   `r3_*`, `r3s`), `safety_slip.cc` (`safety_slip_nzone`, `safety_slip_zones`).
2. Process-level handles stay process-level: the MKL `handle` and function pointers (only `announced` is run
   state), PETSc/MPI. Third-party objects that the current code releases keep being released at the same points;
   the context destructor releases only what is still owned at run end, using the library's own free routine.
   Where the current code never releases something, keep that and note it in the page (do not add frees that run
   at process exit unless they cannot change output).
3. Keep `group_data_frozen` freeze/unfreeze pairing (an RAII guard is welcome if it does not change order).
4. Keep the per-worker partition and summation order of the BiCG arrays exactly (bytes depend on it).
5. Tests: new `tests/unit/solver_state_test.cc` (shared pattern item 8), plus one repeated-cache check per cache
   kind you can reach through public functions (map cache free/refill, MPC tie map clear).
6. Page `ProjectDocs/manual-developer/solver_state.md` (inventory: moved, deferred with reason, process-level)
   and README index entry.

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

so.cc
so_bicg.cc
so_linear.cc
mpc.cc
map.cc
group.cc
rotate3d.cc
safety_slip.cc
solver_state.h
run_context.h (one include and one member line)
tochnog.h (declarations of the state you move only; never the record enum)
tests/unit/solver_state_test.cc
ProjectDocs/manual-developer/solver_state.md
ProjectDocs/manual-developer/README.md
odd/factory/w4-team-b.md

## Acceptance criteria

- WB1: the listed state lives in `tn::SolverState`, or each remaining item is listed as deferred with its reason.
- WB2: library handles released as before (no new release at exit that can change output); documented.
- WB3: BiCG worker partition and summation order unchanged; freeze/unfreeze pairing kept.
- WB4: unit tests pass; audit exits 0 with unchanged counts; full gate PASS.
- WB5: page and README index present.

## Log

- coder 2026-12-22 19:23 commit 0ae3a382: moved the P3.6 solver, BiCG/CSR, optional-backend announcements,
  MPC, map/convection, group, rotate3d and safety-slip state into `tn::SolverState` under `RunContext::solver`;
  kept `solve_control_start` global for its `top.cc` consumer and kept the MKL handle/function pointers process-local.
  Added ownership release at context end, preserved existing invalidation/freeze points and BiCG worker partition and
  summation expressions, and added `solver_state_test.cc` for defaults, context independence, repeated MPC clearing
  and map free/refill. Added `solver_state.md` and the developer README entry. `g++ -std=gnu++17 -fsyntax-only -iquote .`
  passed for all eight production sources, the new test and `run_context.cc`; `git diff --check` and encoding checks
  passed. No unit test, buffer audit, suite or gate was run, and this Log names no gate report yet. The independent
  explore/writer/verify subagents were unavailable; the tester must independently review the diff, execute the unit
  tests and use the orchestrator's report for WB4. Focus on optional SuiteSparse/MKL branches, non-owning BiCG views,
  destructor double-release guards, and WB1-WB5.
  STATUS: done


- orchestrator 2026-12-22: quick gate `w4-team-b-q1` PASS on 5fb549cc (clean build; audit rc 0 with unchanged counts
  "REVIEW 20, ok 3501, skip 662, unresolved 277"). Report: ~/dev/tochnog-factory/reports/w4-team-b-q1.txt. The quick
  build has the SuiteSparse/AMGCL/MKL branches the build script enables on this machine; check the report for which.
  Tester round 1: review WB1-WB5 on `port/integration..HEAD` (release at context end without double release, BiCG
  partition/summation order, freeze/unfreeze pairing); you may compile and run the unit tests against the gate objects
  in ~/dev/tochnog-factory/work/w4-team-b-q1/src as scripts/unit_tests.sh does (one job, AGENTS.md limits, scratch
  under ~/dev/tochnog-factory/scratch/w4-team-b).
  STATUS: handed to tester

- tester 2026-12-22 19:40 commit adb023d2: reviewed 0ae3a382 on `port/integration..HEAD` and ran the unit tests
  against the quick-gate objects (~/dev/tochnog-factory/work/w4-team-b-q1/src) the way scripts/unit_tests.sh does.
  The coder's solver_state_test.cc asserted `map_cache_max==0` after one `db_put(ELEMENT,0)`, but db_put allocates
  with the MAXIMAL heuristic (index 0 -> max 1, extra slot inactive); fixed to `==1` with an inactive-slot check
  (`nnol[1]==-1`). Re-ran: solver_state_test passes 62 checks. On this branch alone p3_input_define_test and
  p3_solver_fallback_test fail with "no active run context": both drive an in-process run without a RunScope, and
  installing one (team A's surface `tests/unit/*.cc`) makes both pass (verified 17 and 9 checks) — a cross-team
  dependency, not a team-B defect. Audit rc 0 with unchanged counts (REVIEW 20, ok 3501, skip 662, unresolved 277,
  same as the quick gate); encoding byte-identical to base on every changed source; `git diff --check` clean.
  Verdict: WB1 PASS (all listed state moved or deferred with reason; MKL handle/pointers stay process-level,
  solve_control_start stays a global for its top.cc consumer), WB2 PASS (the SolverState destructors never run at
  CLI exit, which ends via exit(0); PetscSolver still frees solve_solution at its existing point), WB3 PASS (BiCG
  partition/summation order and get_group_data freeze/unfreeze pairing byte-identical), WB4 PASS for the team-B test
  and audit — full gate still to be run by the orchestrator (the only Log gate report is the quick gate
  w4-team-b-q1: build+audit only, no unit tests/suite/byte gate; the two P3.0 failures belong to team A),
  WB5 PASS (solver_state.md and the README index entry present).
  STATUS: done

- orchestrator 2026-12-22: full gate deferred. Team B tester found that the P3.0 in-process tests
  (`p3_input_define_test`, `p3_solver_fallback_test`) fail on a single wave 4 branch with "no active run context";
  team A installs the RunScope in those tests. Order: A full gate and merge first, then `port/integration` is merged
  into this branch and its full gate runs on that merge.
  STATUS: waiting for team A merge

- orchestrator 2026-12-22: merged `port/integration` (team A, aa70dc0e) into this branch; the only conflict was
  `run_context.h`, resolved by keeping the database and input members first and this unit's member after them.
  Full gate `w4-team-b-f1` queued on this merge.
  STATUS: handed to orchestrator (full gate)

- orchestrator 2026-12-22: full gate `w4-team-b-f1` FAIL at build: unit test `solver_state_test` aborted with "no
  active run context" because `db_initialize` now needs a context (team A moved the database into it). Seam fix by the
  orchestrator: one `tn::RunScope` on context `a` before `db_initialize` (test only). Full gate `w4-team-b-f2` queued.
  STATUS: handed to orchestrator (full gate)

- orchestrator 2026-12-22: full gate `w4-team-b-f2` FAIL at build: unit tests pass (solver_state_test 62 checks), but 6
  suite checks fail, all `mesh_rotate_*` with rc 1 ("control_mesh_rotate could not start the 3D calculation").
  Cause: `rotate3d_program_put` aliased the moved `char[PATH_MAX]` member through a `char *`, so
  `sizeof(rotate3d_program)` became the pointer size and `readlink` truncated the executable path to 7 bytes. Fix by
  the orchestrator: an array reference (`auto &`) keeps the size. A scan of every wave 4 diff for `sizeof` on a pointer
  alias of run state found no other case. Full gate `w4-team-b-f3` queued.
  STATUS: handed to orchestrator (full gate)

- orchestrator 2026-12-22: full gate `w4-team-b-f3` PASS on 37bbec32 (1996 suite checks OK, unit tests pass; output
  identical on 2181 inputs). Report: ~/dev/tochnog-factory/reports/w4-team-b-f3.txt. WB4 PASS. Merged into
  `port/integration`.
  STATUS: merged
