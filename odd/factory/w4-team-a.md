# Wave 4, team A: wire the database into the run context, and P3.3a input state

Branch `port/w4-team-a`, based on `port/integration`. Rules: `odd/factory/RULES.md`. Spec:
`odd/tasks/cpp-port-factory.md` T7f (S4, S7); plan: `ProjectDocs/manual-developer/p3_database_plan.md` (read
sections 1, 2, 3, 4, 6 and the row of your stage). Line numbers in the plan predate waves 2-3: locate code by name.
Background from wave 3: `ProjectDocs/manual-developer/run_context.md` (P3.1) and `database_storage.md` (P3.2).

Hard constraint: outputs stay byte-identical to the frozen C oracle on 2181 inputs (full gate), the CLI keeps its
stdout, stderr and exit status, `scripts/audit_db_buffers.py` exits 0 with unchanged counts. Tests never read Git
history or a fixed commit. Work in bounded chunks, commit after each, report progress in the Log.

## Unit

1. **Database in the context.** `struct RunContext` gets a member `Database database;` (include `db_storage.h`).
   `tn::current_database()` returns `tn::current_run().database`. Remove the file-scope reference bindings at the
   top of `database.cc` (`auto &dbl_data = tn::current_database().dbl_data;` and the four like it): they bind once at
   static initialization, which is incompatible with a per-run owner. Replace them with access through the current
   run, hoisted once per function in loops (shared pattern item 3). The free `db_*` API and every call site keep
   their signatures.
2. **Lifetime.** Find every path that reads the database before `main` installs its `RunScope` (static
   initializers) or after `main` leaves it. Known one: `main` in `tn.cc` returns `error.status` from its `catch`,
   which destroys the context before the glibc `on_exit` handler `exit_gid_error_handler` (in `miscel.cc`, owned
   by team D this wave, do NOT edit it) runs. Establish whether the CLI can reach that `catch` (CLI `tn::fatal` uses
   `std::exit`); write the answer, with evidence, in your page. Do not change CLI exit behaviour.
3. **InputState (P3.3, first part).** The file-scope parser state of `input.cc` (plan 2.2: `counter_a..d`, define
   state, `define_words` / `define_strings` / `define_nstring`, include stream and flags,
   `input_abaqus_switch_global`, arithmetic/conditional state and buffers, `saved_first_value`,
   `has_saved_first_value`, `mrange_limit/given`, `mstring_limit/given`) and `mrange_run_limit` of `range.cc` move
   into `tn::InputState` in the new header `input_state.h`, context member `input`. Owned streams and token buffers
   become RAII members. Parser call order and recursion stay as they are. The `initia.cc` switch and dof-layout
   globals are NOT in this unit (they have consumers in every file; stage P3.3b in wave 5).
4. **Tests.** Fix every existing unit test in `tests/unit/` that now needs an active context (install a
   `RunScope`; change nothing else in it). New `tests/unit/input_state_test.cc` (shared pattern item 8) plus an
   experimental check: two fresh contexts each get an empty database and fresh input state.
5. **Pages.** New `ProjectDocs/manual-developer/input_state.md`; update `database_storage.md` and `run_context.md`
   (database now a context member, the lifetime findings of item 2); README index entry for the new page.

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

database.cc
db_storage.h
run_context.h
run_context.cc
input.cc
range.cc
input_state.h
initia.cc (only the post-calculation name bindings to the database and the functions that use them)
tochnog.h (declarations of the state you move only; never the record enum)
tests/unit/*.cc (new input_state_test.cc; existing tests only to install a RunScope)
ProjectDocs/manual-developer/input_state.md
ProjectDocs/manual-developer/database_storage.md
ProjectDocs/manual-developer/run_context.md
ProjectDocs/manual-developer/README.md
odd/factory/w4-team-a.md

## Acceptance criteria

- WA1: `Database` is a `RunContext` member; no file-scope binding to database state remains; free API unchanged.
- WA2: lifetime question of item 2 answered with evidence in the page; CLI exit behaviour unchanged.
- WA3: `input.cc` / `range.cc` run state lives in `tn::InputState`, or each remaining item is listed as deferred
  with its reason.
- WA4: unit tests (new and fixed) pass; audit exits 0 with unchanged counts; full gate PASS.
- WA5: pages and README index present.

## Log

- coder 2026-12-22 19:00 commit pending: Mapped the database aliases, parser globals, and context lifetime boundary; no gate report is named. Implementation, unit updates, documentation, and permitted syntax checks remain; estimate 2–3 hours.

- coder 2026-12-22 19:00 commit pending: Blocked before implementation. `initia.cc:88-90` binds both post-calculation name vectors to `tn::current_database()` at static initialization; `tn.cc:43` installs the first `RunScope` only in `main`, and `run_context.cc` makes `current_run()` fatal without a scope. Wiring `current_database()` to the active context therefore requires removing those bindings and accessing the current database in the four functions at `initia.cc:93-118`. `initia.cc` is outside the allowed edit surfaces. No tests or gates were run; no gate report is named in this log. Tester: verify the lifetime fix and both post-calculation name vectors once the orchestrator resolves the edit boundary.
  STATUS: blocked: needs initia.cc because its file-scope database bindings execute before the first RunScope and cannot follow the active context

- orchestrator 2026-12-22: blocker accepted. `initia.cc` is added to the allowed surfaces, limited to the file-scope
  bindings of the post-calculation name vectors to `tn::current_database()` and the functions that use them; no other
  team edits `initia.cc` in wave 4, and its switch and dof-layout globals stay out of this unit (wave 5). Coder round
  2: implement the whole unit.
  STATUS: handed to coder

- coder 2026-12-22 19:04 commit pending: Mapped database bindings, parser ownership, and the known CLI lifetime path; no gate report is named. Implementation, context-aware unit updates, documentation, and permitted syntax checks remain; estimate 2 hours.

- coder 2026-12-22 19:08 commit pending: Context-owned database and parser state are implemented; permitted syntax checks succeeded for the changed production files and seven adapted test sources, but no unit test or gate has run. Documentation, additional checks, review, and commit remain; estimate 45 minutes. The documentation worker was unavailable, so documentation is being completed inline.

- coder 2026-12-22 19:10 commit pending: Moved database and parser state into RunContext, removed static database bindings, installed RunScope in affected existing unit sources, added the fresh-context unit source, and documented the CLI/throw-mode lifetime boundary. Permitted g++ -std=gnu++17 -fsyntax-only checks succeeded for database.cc, initia.cc, run_context.cc, input.cc, range.cc and all eight changed/new unit sources; git diff --check succeeded and changed sources remain ASCII. No gate report is named; no unit tests, audit, builds, or gates were run. Independent verification worker was unavailable. Tester: inspect context lifetime, parser ownership, nested scopes and defaults, then base verdict on the orchestrator gate report.
  STATUS: done

- orchestrator 2026-12-22: quick gate `w4-team-a-q1` PASS on 1cee9c67 (clean build; audit rc 0). Report:
  ~/dev/tochnog-factory/reports/w4-team-a-q1.txt. Audit counts changed by one: `array_* 1636 -> 1635`, `ok 3501 -> 3500`
  (REVIEW 20, skip 662, unresolved 277 unchanged); WA4 asks for unchanged counts, so the tester must find the removed
  `array_*` call and say whether its removal is behaviour-neutral. Quick skips suite and unit tests; the full gate
  runs them. Tester round 1: review WA1-WA5 on `port/integration..HEAD`; you may compile and run the unit tests
  against the gate objects in ~/dev/tochnog-factory/work/w4-team-a-q1/src as scripts/unit_tests.sh does (one job,
  AGENTS.md limits, scratch under ~/dev/tochnog-factory/scratch/w4-team-a).
  STATUS: handed to tester

- tester 2026-12-22 19:22 commit (this entry): Reviewed `1cee9c67` independently. WA1 PASS: `RunContext` owns `Database`, `current_database()` resolves the active member, all former file-scope bindings are function-local, and free API signatures are unchanged. WA2 PASS: `run_context.md` cites the actual `tn.cc` / `tn_error.h` control flow; default CLI `std::exit` keeps the context alive for `on_exit`, while the opt-in throw-mode handler hazard is explicitly deferred to P3.8. WA3 PASS: the parser and range state is in `tn::InputState` with the original defaults and RAII token ownership; no in-scope parser item remains deferred. WA5 PASS: `input_state.md`, both updated context/database pages, and the README index entry are present.
  WA4 FAIL: latest named report `~/dev/tochnog-factory/reports/w4-team-a-q1.txt` is quick-only GATE PASS at `1cee9c67`, with audit rc 0 but `array_* 1635` / `ok 3500`, not the required 1636 / 3501. No `array_*` call was removed: `input.cc:166` still executes `array_set(define_nstring, 0, MDEFINE)`. The new `auto &define_nstring = st.define_nstring` alias hides the former 200-element array declaration from `scripts/audit_db_buffers.py:425-428`, so that one call is no longer emitted as an `ok` row. Execution is behaviour-neutral, but the unchanged-count acceptance criterion is not met; the production alias/use needs a coder correction, not an expectation change. No full gate report is named in this Log.
  Initially 13/14 manually built unit binaries passed against the q1 objects; `p3_solver_fallback_test` failed 7 checks because both in-process children lacked an active context. Installed only `RunContext` + `RunScope` in that existing fixture. Focused rerun: 8 passed, 0 failed. Complete rerun: all 14 test binaries rc 0, including `input_state_test`, `db_api_test` (69/69), `p3_input_define_test` (17/17), `p3_solver_fallback_test` (8/8), `p3_worker_failure_test` (15/15), and `run_context_test`. `git diff --check` PASS; changed test remains ASCII. Risk: item 4 (run lifetime across worker dispatch), covered by the focused worker/error/in-process tests above and still requiring the full byte gate.
  STATUS: fail: WA4 (audit counts changed at input.cc:166; full gate report also pending)

- orchestrator 2026-12-22: WA4 audit-count finding accepted as an audit visibility gap, not a code defect: the
  tester showed `array_set(define_nstring, 0, MDEFINE)` still runs on the same 200-element storage, and
  `scripts/audit_db_buffers.py` cannot see array sizes declared as struct members in the new `*_state.h` headers. Every
  wave 4 unit hits the same gap, so the orchestrator teaches the audit to read the state headers after the merge and
  requires the integration counts to return to baseline (or each difference explained). No coder correction needed.
  Full gate `w4-team-a-f1` queued on a540fb37.
  STATUS: handed to orchestrator (full gate)

- orchestrator 2026-12-22: full gate `w4-team-a-f1` PASS on 05193773 (suite and unit tests pass; output identical on
  2181 inputs). Report: ~/dev/tochnog-factory/reports/w4-team-a-f1.txt. WA4 PASS with the audit visibility note above.
  Merged into `port/integration`.
  STATUS: merged
