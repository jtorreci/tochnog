# Wave 6, team A: P3.8a embedded lifecycle closeout

Branch `port/w6-team-a`, based on `port/integration`. Rules: `odd/factory/RULES.md`. Spec:
`odd/tasks/cpp-port-factory.md` T7h (S4, S7); plan: `ProjectDocs/manual-developer/p3_database_plan.md` (sections 3,
4 row P3.8, 5, 6). Background: `run_context.md`, `worker_state.md` (wave 5 pool ownership), `error_path` pages (P2).
Line numbers in the plan predate waves 2-5: locate code by name.

Hard constraint: outputs stay byte-identical to the frozen C oracle on 2181 inputs (full gate), the CLI keeps its
stdout, stderr and exit status, `scripts/audit_db_buffers.py` exits 0. Tests never read Git history or a fixed
commit. Work in bounded chunks, commit after each, report progress in the Log.

## Unit

Plan row P3.8: "Route embedded termination through the boundary, join the pool on all returning paths, and destroy
contexts in reverse dependency order."

1. **Embedded entry.** Implement `tn::run_main` exactly as declared in `tn_run.h` (contract fixed by the
   orchestrator; do not change the declaration or its comment) in a new `tn_run.cc`, and add it to `makefile` (both
   makefiles if the Windows one lists objects). Move the body of `main` (`tn.cc`) into it. `main` keeps only the
   command-line boundary: call `tn::run_main`, then end the process with the returned status. Everything that today
   ends the process on the way (the `exit(0)` at the end of `exit_tn` in `miscel.cc`, `rotate3d.cc` `std::exit`,
   the two `exit(TN_EXIT_STATUS)` in `print_vt.cc`, `exit(1)` in `hypo.c`) becomes a return of status through the
   boundary (P2 error path / a typed stop), with the same stdout/stderr bytes and the same status at the CLI.
2. **Exit handlers.** `on_exit( exit_gid_error_handler, ... )` (glibc) runs the GiD error print on a non-zero exit.
   In `run_main` this must happen at the boundary for the run that failed, once, before its context is destroyed, and
   it must not be registered again per call. CLI output (the GiD error files and their bytes) stays identical. Keep
   the non-glibc build compiling.
3. **`control_mesh_rotate` (2D to 3D).** `rotate3d_exec` continues with a generated 3D input (today by re-running the
   program). Show with evidence what it does now; in embedded mode the 3D continuation must return its status through
   `run_main` and must run in its own fresh context after the 2D context is destroyed. Same bytes and status at the CLI.
4. **Teardown order.** On normal return, on a `tn::fatal_error`, and on any other exception escaping a run: stop and
   join the worker pool, then destroy the context members in reverse dependency order (plan section 3.3), then
   unwind `RunScope`. Document the order in `run_context.md`. No worker thread and no `RunScope` survives
   `run_main`. Nested `RunGuard` keeps rejecting a second concurrent run.
5. **Tests.** New `tests/unit/p3_lifecycle_test.cc`, each case in a forked child inside a `mktemp -d` directory, as
   `p3_solver_fallback_test.cc` does: `run_main` twice on the same small input (statuses and output files equal); a
   failing input (unknown keyword) then a valid one (status, stderr text, then success); a `print_vt` error stop and
   a `hypo.c` invalid-porosity stop, each returning the CLI status without ending the child; no live worker after
   return (with `options_processors 4`). The full second-run matrix is team B's: do not write it.
6. **Pages.** New `ProjectDocs/manual-developer/embedded_lifecycle.md` (entry contract, every former direct exit and
   its new route, teardown order, what M19 may now rely on); update `run_context.md`; README index entry.

## Shared pattern (wave 6)

Team B writes the second-run matrix against `tn_run.h` in `tests/unit/` and reports production defects it finds to
the orchestrator, who routes them to you. Team C converts strings in `db_records.cc`, `calcul_force.cc`, `bounda.cc`,
`initia.cc`, `database.cc`: do not touch those files.

1. Run state stays in the existing state structs; no `reset()`; access through `tn::current_run()`.
2. Byte identity: keep evaluation order and every message schedule. Check 1 and 4 workers (`options_processors`).
3. Checks you may run yourself, one job, AGENTS.md limits: `g++ -std=gnu++17 -fsyntax-only -iquote . <file>.cc` on
   each file you change (`gcc -fsyntax-only` for `hypo.c`). After the orchestrator names a gate report in this Log,
   you may compile and run unit tests against the objects in `~/dev/tochnog-factory/work/<label>/src` the way
   `scripts/unit_tests.sh` does. Never report a test as passing unless you ran it.

## Allowed edit surfaces

tn.cc
tn_run.cc
miscel.cc (exit_tn, the GiD exit handler and their callers' status only)
rotate3d.cc
print_vt.cc
hypo.c
hypoplas.cc (only the C bridge call that carries the hypo.c stop status)
tn_error.h
sysposix.cc (pool stop/join on returning paths only)
run_context.h
run_context.cc
makefile
`makefile - Windows-Mingw64`
tests/unit/p3_lifecycle_test.cc
tests/unit/*.cc (existing tests only to adapt to the new entry or install a RunScope)
ProjectDocs/manual-developer/embedded_lifecycle.md
ProjectDocs/manual-developer/run_context.md
ProjectDocs/manual-developer/README.md
odd/factory/w6-team-a.md

## Acceptance criteria

- WA1: `tn::run_main` implements `tn_run.h`; `main` is only the boundary; CLI stdout, stderr, files and status
  unchanged (full gate).
- WA2: no direct process exit remains on a run's path (list every former site and its route in the page).
- WA3: the GiD error print and `control_mesh_rotate` behave as before at the CLI and return status embedded.
- WA4: pool joined and context destroyed on every returning path; no live worker or `RunScope` after return.
- WA5: unit tests (new and existing) pass; audit exits 0 (count changes explained); full gate PASS.
- WA6: page and README index present.

## Log

- coder 2026-12-23 07:55 commit 0e0f050c: Implemented `tn::run_main` with ordered fresh-context teardown, boundary GiD/database error handling, partial VTK restoration, returned hypoplasticity status, and fresh-context 2D-to-3D continuation. Added the five forked lifecycle cases and the embedded lifecycle/run-context documentation. The complete P3.8 implementation+tests+docs slice is this one commit (767 insertions, 157 deletions); no further code slice is pending from the coder.
  Evidence: `g++ -std=gnu++17 -fsyntax-only -iquote .` passed for tn.cc, tn_run.cc, miscel.cc, rotate3d.cc, print_vt.cc, hypoplas.cc, run_context.cc and tests/unit/p3_lifecycle_test.cc; `gcc -fsyntax-only hypo.c` passed; `git diff --check` passed; source encodings were preserved. No unit test, buffer audit, tochnog run or gate was run by the coder, and no earlier gate report is named in this Log. Independent explore/worker/verify subagents were unavailable; the static review was completed inline.
  Tester: review WA1-WA6, especially exact error artifacts, partial VTK bytes, worker-originated GiD suppression, 1/4-worker repeated runs and both rotation stages. Run the new lifecycle test with the gate objects when permitted. The orchestrator's quick/full gate reports and audit remain required; no functional or byte-identity PASS is claimed here.
  STATUS: done
- orchestrator 2026-12-23 08:00: quick gate `w6-team-a-q1` on c1c37c4b: GATE PASS (clean build, audit rc=0); report
  `~/dev/tochnog-factory/reports/w6-team-a-q1.txt`, objects in `~/dev/tochnog-factory/work/w6-team-a-q1/src`. Handed
  to tester round 1; the full gate `w6-team-a-f1` runs in parallel on the same commit plus this entry.
- orchestrator 2026-12-23 09:58: tester round 1 (Gemini via agy) produced no verdict: from 08:23 it sat on "root agent
  idle; waiting for 1 background task(s) to finish" until a power cut stopped the machine. Its uncommitted work (a
  rewrite of `tests/unit/p3_lifecycle_test.cc`, +345/-41, never compiled or run) is saved outside the worktree at
  `~/dev/tochnog-factory/salvage/w6-team-a-tester-r1-partial.patch`; the worktree was reset to d26521d5. Tester round 1
  is relaunched: you may apply and reuse that patch, but only what you compile and run counts. Run every build and test
  in the foreground; do not start background tasks. Note d26521d5: the full gate now honours
  `odd/factory/accepted-diffs.txt` (L27), so the two rotate3d error-path `.dat` files of `w6-team-a-f1` are an accepted
  divergence, not a finding; the full gate reruns after your verdict.
- orchestrator 2026-12-23 10:20: the relaunched Gemini tester stopped on `429 RESOURCE_EXHAUSTED` (quota) with its work
  uncommitted, saved at `~/dev/tochnog-factory/salvage/w6-team-a-tester-r1b-partial.patch`, which is the more complete of
  the two patches. Tester round 1 now runs on MiniMax M3 (L28). The notes of the 09:58 entry still hold.
