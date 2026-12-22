# Wave 4, team C: P3.4 serial control and assembly state

Branch `port/w4-team-c`, based on `port/integration`. Rules: `odd/factory/RULES.md`. Spec:
`odd/tasks/cpp-port-factory.md` T7f (S4, S7); plan: `ProjectDocs/manual-developer/p3_database_plan.md` (read
sections 1, 2, 3, 4, 6 and the row of your stage). Line numbers in the plan predate waves 2-3: locate code by name.
Background from wave 3: `ProjectDocs/manual-developer/run_context.md` (P3.1) and `database_storage.md` (P3.2).

Hard constraint: outputs stay byte-identical to the frozen C oracle on 2181 inputs (full gate), the CLI keeps its
stdout, stderr and exit status, `scripts/audit_db_buffers.py` exits 0 with unchanged counts. Tests never read Git
history or a fixed commit. Work in bounded chunks, commit after each, report progress in the Log.

## Unit

Stage P3.4 (plan 2.2 and 2.3 rows of the files below): serial control flags, snapshots, the RNG sequence and
serial assembly scratch move into `tn::SerialState` in the new header `serial_state.h`, context member `serial`
(sub-structs per source file are welcome inside it).

1. Sources: `top.cc` (`step_*`, `timestep_control_entry`, `bounda_rhside_snapshot*`, `first_step_last_icontrol`,
   `material_state_post_pass`, `warned`), `calcul.cc` (`calcul_modify_*`), `area.cc` (`sen_freeze_*`), `elem.cc`
   (`node_nel`, `delete_capture_iteration`, `node_lhside`, `node_rhside`, `node_dof_tmp`, `inertia_summed_*`,
   `node_inertia_materi*`), `general.cc` (`disp_primary_reference`, `groundflow_apply_skip`), `calcul_force.cc`
   (`pef_vel_prev*` and both `warned_*` sets), `data.cc` (`clone_map`, `clone_map_len` ONLY; `print_mesh_dof_done`
   belongs to team D), `extrude.cc` (`extruded`), `nonloc.cc` (`nonlocal_softvar_stride`), `math.cc` (`iset`,
   `gset`, `ix1`, `ix2`, `ix3`, `r`, `iff`), `materi.cc` (`sri_warning_done`), `stress.cc` (`plasti_uncon_*`),
   `post.cc` (`post_node_in_range`, `post_found_element`, `post_point_search_*`).
2. RNG: one run-owned sequence, same call order, negative-seed reinitialization unchanged; do not split streams.
   The characterization test `tests/unit/p3_math_rng_test.cc` must keep passing unchanged (it may need only a
   `RunScope`).
3. Pointer workspaces (`node_lhside`, ...) become vectors with identical indexing and identical growth points.
4. Values read inside parallel loops (`calcul_modify_*`, assembly arrays) are reached through the run installed
   on each worker; hoist the reference once per function.
5. Tests: new `tests/unit/serial_state_test.cc` (shared pattern item 8), plus: the RNG sequence of a fresh context
   equals the known first values, and a second fresh context restarts it.
6. Page `ProjectDocs/manual-developer/serial_state.md` (inventory: moved, deferred with reason) and README index.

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

top.cc
calcul.cc
area.cc
elem.cc
general.cc
calcul_force.cc
data.cc (clone_map only)
extrude.cc
nonloc.cc
math.cc
materi.cc
stress.cc
post.cc
serial_state.h
run_context.h (one include and one member line)
tochnog.h (declarations of the state you move only; never the record enum)
tests/unit/serial_state_test.cc
tests/unit/p3_math_rng_test.cc (only to install a RunScope)
ProjectDocs/manual-developer/serial_state.md
ProjectDocs/manual-developer/README.md
odd/factory/w4-team-c.md

## Acceptance criteria

- WC1: the listed state lives in `tn::SerialState`, or each remaining item is listed as deferred with its reason.
- WC2: RNG sequence and call order unchanged; the P3.0 RNG test passes unchanged apart from a `RunScope`.
- WC3: workspaces keep indexing and growth; parallel readers reach the worker's installed run.
- WC4: unit tests pass; audit exits 0 with unchanged counts; full gate PASS.
- WC5: page and README index present.

## Log


- orchestrator 2026-12-22: coder round 1 stopped at 19:05 because the Alibaba token plan quota ran out (provider
  error, not a code problem). Its uncommitted edits are still in this worktree: review them (`git status`, `git diff`),
  keep what is right and finish the whole unit. New coder model for round 2.
  STATUS: handed to coder

- coder 2026-12-22 19:20 commit 93e6c6e7: finished P3.4 (round 2). Reviewed the round-1 draft `serial_state.h`
  (kept, with the deferred list verified against the code) and moved all listed state out of the legacy globals into
  `tn::SerialState` under `tn::current_run().serial`. Files: top.cc (step_* flags, bounda_rhside_snapshot, first_step
  last icontrol, material_state_post_pass, warned), calcul.cc, area.cc (sen_freeze_*), elem.cc (node_nel/node_lhside/
  node_rhside/node_dof_tmp as vectors, inertia_summed_*, node_inertia_materi*), general.cc (groundflow_apply_skip + the
  inertia reads in the parallel loop), calcul_force.cc (pef_vel_prev* as a vector, both warned_* sets), data.cc
  (clone_map as a vector), extrude.cc, nonloc.cc, math.cc (RNG stream: iset/gset/ix1/ix2/ix3/r/iff), materi.cc,
  stress.cc (plasti_uncon_*), post.cc (post_*). `run_context.h` gained one include + one member; `tochnog.h` dropped the
  5 moved externs. Deferred with reason: step_first_of_control (hypoplas.cc), delete_capture_iteration (so.cc),
  disp_primary_reference (so.cc/truss.cc) - consumers outside the unit. `p3_math_rng_test.cc` only gained a RunScope;
  new `tests/unit/serial_state_test.cc` (defaults, independence, RNG restart). Docs: `serial_state.md` + README index.
  Evidence: g++ -std=gnu++17 -fsyntax-only -iquote . passed on every changed .cc and on both tests; encoding stayed
  ASCII (`file`). No gate report is named in this Log yet (orchestrator runs the gates), so I did NOT run the suite or
  claim the unit tests pass - tester: run/verify against the latest gate report named here.
  STATUS: done

- orchestrator 2026-12-22: quick gate `w4-team-c-q1` PASS on 57911c81 (clean build; audit rc 0). Report:
  ~/dev/tochnog-factory/reports/w4-team-c-q1.txt. Audit counts changed: `array_* 1636 -> 1635`, `ok 3501 -> 3502`,
  `unresolved 277 -> 275` (REVIEW 20, skip 662 unchanged; log ~/dev/tochnog-factory/work/w4-team-c-q1/audit.log,
  baseline ~/dev/tochnog-factory/work/integration-w3/audit.log). WC4 asks for unchanged counts: the tester must
  explain each change (moved call, vector instead of pointer, ...) and confirm no buffer contract got weaker.
  Tester round 1: review WC1-WC5 on `port/integration..HEAD`; you may compile and run the unit tests against the gate
  objects in ~/dev/tochnog-factory/work/w4-team-c-q1/src as scripts/unit_tests.sh does (one job, AGENTS.md limits,
  scratch under ~/dev/tochnog-factory/scratch/w4-team-c).
  STATUS: handed to tester

- tester 2026-12-22 19:36 commit (this entry): round 1 reviewed `port/integration..HEAD` and independently checked
  every production hunk in `93e6c6e7^..93e6c6e7`. The coder stayed inside the allowed surfaces; all touched
  production sources remain ASCII. `git diff --check` reports only six carried-over whitespace diagnostics on
  changed `elem.cc` lines (trailing blanks and one space-before-tab), no output-affecting change. Latest gate report
  named in this Log: `~/dev/tochnog-factory/reports/w4-team-c-q1.txt`, quick GATE PASS at `57911c81` (build rc 0,
  audit rc 0; suite and unit tests skipped). Audit deltas are fully accounted for: two `post.cc`
  `POST_*_ELEMENT_GROUP` reads of `&st.post_point_search_group` are now recognized as one-value scalar destinations
  (`unresolved 277 -> 275`, `ok` +2), while `array_set(st.inertia_summed_acc, 0., MDIM)` is no longer counted by
  the scanner's simple-argument filter (`array_* 1636 -> 1635`, `ok` -1). The member is still `double[MDIM]` and
  the call length is still `MDIM`; no destination or contract got weaker. A supplementary full audit TSV comparison
  exceeded its 30 s command limit and was not retried or used as evidence; the bounded `post.cc` comparison exited
  0 and isolated the two verdict changes. Built and ran the tests against the q1 objects with one job, `LC_ALL=C`,
  `ulimit -v 4000000` and `timeout 120`: coder `serial_state_test` 30 passed / 0 failed; P3.0
  `p3_math_rng_test` 18 passed / 0 failed. Extended `serial_state_test` now covers every state substructure's
  defaults, cross-context storage independence, and interleaved uniform/normal streams and normal caches. Two
  intermediate extension runs failed only the new next-uniform expectation; the final fixture correctly accounts
  for negative-normal reseeding and its shared two-uniform draw, and passed 60 / 0. Updated `serial_state.md`
  accordingly. Verdicts: WC1 PASS (all listed state moved; exactly `step_first_of_control`,
  `delete_capture_iteration` and `disp_primary_reference` deferred for named out-of-unit consumers); WC2 PASS
  (RNG diff preserves call order/reseed behavior; 18/18 unchanged P3.0 checks plus fresh/interleaved context
  checks); WC3 PASS by diff (same vector sizes, index arithmetic and growth points, worker functions bind the
  installed run); WC5 PASS (developer page and README index). WC4 has no PASS verdict yet: focused tests pass and
  quick audit rc 0 is explained above, but no full gate report is named in this Log; the orchestrator must run the
  new 60-check test, the complete suite and the 2181-input byte comparison. Independent verifier launch was not
  admitted by the runtime and was not retried. Risk: item 4 (concurrency), addressed by the context/RNG checks and
  still requiring the full gate.
  STATUS: done

- orchestrator 2026-12-22: tester verdict WC1-WC3, WC5 PASS, audit deltas explained (scanner visibility, no weaker
  contract; the orchestrator restores audit visibility of the state headers after the merge). Full gate
  `w4-team-c-f1` queued on this commit.
  STATUS: handed to orchestrator (full gate)

- orchestrator 2026-12-22: full gate deferred. Team B tester found that the P3.0 in-process tests
  (`p3_input_define_test`, `p3_solver_fallback_test`) fail on a single wave 4 branch with "no active run context";
  team A installs the RunScope in those tests. Order: A full gate and merge first, then `port/integration` is merged
  into this branch and its full gate runs on that merge.
  STATUS: waiting for team A merge

- orchestrator 2026-12-22: merged `port/integration` (team A, aa70dc0e) into this branch; the only conflict was
  `run_context.h`, resolved by keeping the database and input members first and this unit's member after them.
  Full gate `w4-team-c-f1` queued on this merge.
  STATUS: handed to orchestrator (full gate)

- orchestrator 2026-12-22: full gate `w4-team-c-f1` PASS on 56be06f9 (suite and unit tests pass; output identical on
  2181 inputs). Report: ~/dev/tochnog-factory/reports/w4-team-c-f1.txt. WC4 PASS. Merged into `port/integration`.
  STATUS: merged
