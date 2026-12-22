# Wave 3, team B: P3.1 run context shell

Branch `port/w3-team-b`, based on `port/integration`. Rules: `odd/factory/RULES.md`. Spec:
`odd/tasks/cpp-port-factory.md` T7e (S4, S7); plan: `ProjectDocs/manual-developer/p3_database_plan.md` (read sections 1, 3, 4, 6 and the row of your stage).
Line numbers in the plan were taken before wave 2 moved the record table out of `database.cc` (now
`db_records.cc`); locate code by name, not by line.

Hard constraint for every stage: outputs stay byte-identical to the frozen C oracle on 2181 inputs (full gate),
the CLI keeps its stdout, stderr and exit status, `scripts/audit_db_buffers.py` exits 0. Tests never read Git
history or a fixed commit. Work in bounded chunks, commit after each, report progress in the Log.

## Unit

Stage P3.1 (plan section 3.2 and 3.3): add the context types and the access path, leaving every global in place.

1. New `run_context.h` / `run_context.cc`: `tn::RunContext` (empty or near-empty shell for now: later stages move
   members in), `tn::RunScope` (RAII: installs a `thread_local` active-context pointer on the calling thread and
   restores the previous one), `tn::current_run()` (fails through `tn::fatal` with a clear message when no context
   is active: absence is a programming error), and a serialized-API guard (a process-wide mutex or flag that refuses
   a second concurrent in-process run with an unsupported-concurrency error).
2. `tn.cc` main: create one `RunContext` and a `RunScope` around the whole run, without changing stdout, stderr or
   exit status (including `std::exit` paths of `tn::fatal`).
3. Worker propagation: each pool dispatch in `sysposix.cc` (and the equivalents in `sysother.cc` / `syssgi.cc`)
   installs the dispatching thread's context in each worker for the duration of the dispatch.
4. Unit tests `tests/unit/run_context_test.cc`: scope install/restore and nesting, current_run without context,
   worker propagation at 1 and 4 workers, the concurrency guard.
5. Add the new translation unit to both makefiles and to `scripts/build_safe.sh` file lists if it has one.
6. Developer page `ProjectDocs/manual-developer/run_context.md` plus the README index entry.

## Allowed edit surfaces

run_context.h
run_context.cc
tn.cc
tn_error.h
sysposix.cc
sysother.cc
syssgi.cc
makefile
makefile - Windows-Mingw64
scripts/build_safe.sh (file lists only)
tests/unit/run_context_test.cc
ProjectDocs/manual-developer/run_context.md
ProjectDocs/manual-developer/README.md
odd/factory/w3-team-b.md

## Acceptance criteria

- WB1: RunContext, RunScope, current_run and the guard exist with the semantics of item 1, unit-tested.
- WB2: the CLI runs inside one context; workers see the dispatching context (test at 1 and 4 workers).
- WB3: no global moved yet; CLI stdout, stderr and exit status unchanged.
- WB4: full gate PASS.
- WB5: developer page and README index present.

## Log

- coder 2026-12-22 15:56 commit 4744adbc: Inspected the P3 plan and dispatch paths. Implementation and unit coverage remain; estimate 45 minutes. Existing error-path unit tests dispatch without a context, so worker propagation must preserve that legacy case. No gate report is named.
  STATUS: in progress

- coder 2026-12-22 15:59 commit 88016d9c: Added the run context shell, serialized entry guard, CLI scope, worker propagation in the three assigned backends, makefile wiring, unit tests and developer documentation. The test runner discovers the new test automatically. `git diff --cached --check` passed and edited sources remain ASCII. No gate report is named in this Log; no build, unit test or factory gate was run by this agent. The buffer audit timed out at 30 seconds; its result is unknown. Independent verifier admission was unavailable. Tester: inspect guard lifetime, nullable compatibility for existing context-free worker tests, nested dispatch, pool reuse and SGI callback; verify WB1-WB5 against the orchestrator gate reports. Risk: item 4 (concurrency).
  STATUS: blocked: awaiting orchestrator gate and buffer audit results

- orchestrator 2026-12-22 commit 0e413e5f: quick gate `w3-team-b-q1` PASS (clean build, audit 0; quick skips the
  suite and unit tests, the full gate runs them). Report: ~/dev/tochnog-factory/reports/w3-team-b-q1.txt.
  Orchestrator review: design matches plan 3.2; WB5 is missing the README index entry. Tester round 1: review
  WB1-WB5 on `port/integration..HEAD`; you may build and run `tests/unit/run_context_test.cc` yourself (one job,
  AGENTS.md limits); the full gate runs after your verdict.
  STATUS: handed to tester

- tester 2026-12-22 16:08 commit (this entry): independently reviewed `port/integration..0e413e5f`, including all
  context, dispatch, build wiring and documentation hunks. WB1 PASS: the shell, nesting/restoration, missing-context
  fatal status and exact diagnostic, concurrent and nested guard rejection with exact diagnostic, and guard release
  are implemented and unit-tested. WB2 PASS: the CLI wraps the whole run; focused dispatch tests pass at 1 and 4
  workers and now also pin context replacement, pool shrink/reuse and nested worker dispatch. WB3 PASS by diff:
  no existing global moved, no output call or exit path changed, and worker scopes restore the prior pointer;
  byte identity remains subject to WB4. WB5 PASS: `run_context.md` and its README index entry are present in
  `88016d9c` (the earlier orchestrator note about a missing index is superseded by the committed diff). Added only
  test and developer-documentation assertions; no production source changed. Focused `run_context_test` built against
  the quick-gate objects and ran once with `LC_ALL=C`, one job, `ulimit -v 4000000` and `timeout 120`: PASS,
  `run_context_test: passed`. `git diff --check` PASS and touched sources remain ASCII. WB4 has no PASS verdict yet:
  the latest report named in this Log is `~/dev/tochnog-factory/reports/w3-team-b-q1.txt`, quick-only GATE PASS at
  `0e413e5f` (clean build and audit 0; suite and unit tests explicitly skipped). No full gate report is named;
  the orchestrator's full gate must verify the added tests and byte identity on 2181 inputs. Risk: item 4
  (concurrency), covered by the focused tests above and still requiring the full gate.
  STATUS: done

- orchestrator 2026-12-22 commit 7a51d792: confirmed the README index entry is present (my earlier note came from a
  truncated diff stat). Full gate `w3-team-b-f1` queued on this commit.
  STATUS: queued for full gate

- orchestrator 2026-12-22 commit 38f73c8a: full gate `w3-team-b-f1` PASS (build with suite and unit tests, audit 0, byte-identical on 2181 inputs). Merging into port/integration.
  STATUS: done
