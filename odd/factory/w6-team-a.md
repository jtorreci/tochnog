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
- tester 2026-12-23 10:35 commit (this entry): reviewed the coder slice `0e0f050c` independently (`git diff
  c308083f..0e0f050c`, 15 files, +767/-157) and extended `tests/unit/p3_lifecycle_test.cc` from 5 to 10 forked cases
  (+381/-51 in this commit, with 8 lines added to `ProjectDocs/manual-developer/embedded_lifecycle.md`). The salvaged
  patches of the two aborted tester rounds were read as ideas only; every case below was written, compiled and run by
  me.
  Evidence (all run by me, in the foreground, one job, `ulimit -v 4000000`, against the objects of the gate named in
  this Log, `~/dev/tochnog-factory/work/w6-team-a-q1/src`, the way `scripts/unit_tests.sh` does):
  - `p3_lifecycle_test`: passed (10 forked cases) - the same input twice with 1 and with 4 workers (identical console
    and identical files), failure-then-success with an A/B/A artifact comparison, the database snapshot stop (`.dbs`
    plus GiD error files, identical bytes on a repeated stop), the `print_vt` stop (0-byte partial file, GiD error
    files), the `hypo.c` invalid-porosity stop (status 1, no GiD error files), the 2D-to-3D continuation (message,
    generated input, 3D `.dbs`, and the 3D status returned), the nested RunGuard rejection (status 1, stderr
    diagnostic, the outer guard stays active), an arbitrary exception with a live 4-worker pool (every worker joined,
    the RunScope unwound, the exception propagated, the next run works), the console bytes flushed before the
    return, and the comparison with the frozen C oracle.
  - the whole unit suite (20 files) compiled and run against the same objects: all pass (`rc=0`).
  - a mutation check of the three strongest new assertions (the oracle status, the 3D status, the VTK file size):
    each one fails when it is broken, so the checks are live.
  - `g++ -std=gnu++17 -fsyntax-only -iquote . -Wall` on the test file: clean. `git diff --check`: clean. The source
    encodings are unchanged (`file` before and after the coder slice).
  Gate reports named in this Log: `~/dev/tochnog-factory/reports/w6-team-a-q1.txt` (quick, commit `c1c37c4b`):
  GATE PASS, clean build, audit rc=0 at the wave-5 baseline (array_* 1639, ok 3507, unresolved 274, so no count
  change to explain). The only full report is `~/dev/tochnog-factory/reports/w6-team-a-f1.txt` (full, commit
  `fb897a83`): GATE FAIL at the byte-identical compare, on exactly the two `rotate3d` error-path `.dat` files that the
  owner accepted in `d26521d5` (`odd/factory/accepted-diffs.txt`); its suite was 1996 OK / 0 FALLO, 226/226 runs, audit
  rc=0. The full gate has not been rerun since, so "full gate PASS" is not claimed here.
  Verdict:
  - WA1 PASS: `tn_run.h` is untouched (`git diff c308083f..0e0f050c -- tn_run.h` is empty) and `tn::run_main`
    implements it; `main` is only the boundary (`tn.cc` is 18 lines); the CLI stdout, stderr, status and files are
    unchanged (the full gate compared 2181 inputs; only the two accepted paths differ). My own evidence: the embedded
    run is byte-identical to the frozen C oracle (status, console bytes and every file) for `elasti_poisson_illegal1`
    and `quad6_interface_vtk_error1`.
  - WA2 PASS: no direct process exit remains on a run's path (a grep over the production sources finds only the
    `std::exit` of `tn_error.h` in the default `exit_process` mode, which the CLI no longer uses). The page lists
    every former site and its route: `exit_tn` -> `tn::fatal(0)`; `rotate3d` -> `tn::rotate3d_request`;
    the two `print_vt` branches -> `tn::partial_file_error` plus the size restoration; `hypo.c` -> the return value
    plus the `hypoplas.cc` bridge; the glibc `on_exit` -> the boundary call in `tn_run.cc`.
  - WA3 PASS: the GiD error files and the database snapshot are byte-identical to the frozen C line (oracle
    comparison), the parallel guard keeps the worker stop without GiD files as the C line did, and the rotation keeps
    its message, its generated input and its 3D status.
  - WA4 PASS: no worker thread and no RunScope survive a normal return, a fatal return, a rotation request or an
    arbitrary exception (the exception case starts 4 live pool threads and finds every one of them joined); the nested
    RunGuard is rejected and the outer guard stays active.
  - WA5 PASS for the unit tests and the audit (run by me, and reported by the gate with unchanged counts); the full
    gate PASS is still pending the rerun that follows this verdict, so it is not claimed.
  - WA6 PASS: `ProjectDocs/manual-developer/embedded_lifecycle.md` and the README index entry are present. I added the
    owner-accepted divergence (the two `rotate3d` files that the C line left empty) to the page.
  Findings (for the orchestrator; none of them blocks the merge):
  - F1 (low, code): a fatal raised while the calling thread holds the shared data lock leaves that lock held, and the
    context is then destroyed with a locked `std::mutex` (undefined behaviour; benign with glibc, where
    `pthread_mutex_destroy` only returns EBUSY). Reachable from `tendon.cc:582` and `elem.cc:1302`, where a `db_put`
    under the lock can raise `db_error` -> `tn::fatal`. The C line never unwound, so the mutex was never destroyed.
    Suggested fix in a coder round: release the calling thread's lock at the boundary (`sysposix.cc` keeps the
    `data_locked` flag).
  - F2 (low, docs, outside the allowed surfaces of this unit):
    `ProjectDocs/manual-developer/error_path.md` (lines 4-5, 52-53) and `ProjectDocs/manual-developer/error_exit_output.md`
    (lines 53-54) still describe the old routes (the `on_exit` registration in `main`, the CLI `std::exit`, "these
    branches still exit even in throw mode") and now contradict the implementation; the orchestrator must route the fix.
  - F3 (low, docs): the page does not state that the console bytes of a run are flushed by the production messages
    (`pri()` and the CPU-time line) before `run_main` returns; my `console` case pins that behaviour and the page
    could say it for the M19 host.
  STATUS: done
- orchestrator 2026-12-23 10:50: tester round 1 (MiniMax M3, bf5c8a59) PASS on WA1-WA4 and WA6. WA5 is pending only the
  full gate rerun. All three findings go to coder round 2 (Kimi), and the full gate runs once on the result:
  - F1: release the calling thread's shared data lock at the boundary, so that no context is destroyed with a locked
    `std::mutex`. Add a forked case in `tests/unit/p3_lifecycle_test.cc` that raises a fatal while the lock is held.
  - F2: the orchestrator widens this unit's allowed surfaces to `ProjectDocs/manual-developer/error_path.md` and
    `ProjectDocs/manual-developer/error_exit_output.md`. Make them describe the new routes.
  - F3: state in `embedded_lifecycle.md` that a run's console bytes are flushed before `run_main` returns.
  Keep the tester's ten cases unchanged except where F1 adds one.
- coder 2026-12-23 10:40 commit (this entry): resolved F1-F3. Added idempotent
  `tn::release_caller_data_lock()` in `sysposix.cc`, called it before fatal/partial-file error handling, and added a
  per-attempt guard so arbitrary exceptions and other returns also release the calling thread's legacy data lock before
  context destruction. Added one `caller_lock` forked case to `p3_lifecycle_test.cc`; the previous ten cases are unchanged.
  Updated `embedded_lifecycle.md`, `run_context.md`, `error_path.md` and `error_exit_output.md` with the lock cleanup,
  current error routes and the pre-return console-flush guarantee.
  Evidence: the new test first gave RED at syntax check because `tn::release_caller_data_lock` did not exist. After the
  fix, syntax checks passed for `tn_run.cc`, `sysposix.cc` and `p3_lifecycle_test.cc`. I compiled the changed production
  objects and tests, linked them with the other objects from `~/dev/tochnog-factory/work/w6-team-a-q1/src`, and ran them
  in the foreground, one job, under `ulimit -v 4000000` and `timeout`: `p3_lifecycle_test` passed 11 forked cases;
  `error_path_test` passed; `worker_state_test` passed 18/18; `p3_worker_failure_test` passed 15/15; `run_context_test`
  passed. `git diff --check` passed and all changed sources remain ASCII (no encoding change).
  Reports read: `~/dev/tochnog-factory/reports/w6-team-a-q1.txt` is quick PASS with audit rc=0;
  `~/dev/tochnog-factory/reports/w6-team-a-f1.txt` is the older full FAIL only on the two owner-accepted rotate3d files.
  I did not run a gate, the buffer audit, the complete unit suite or the validation suite, and claim no new full-gate or
  byte-identity PASS. The independent `gentle-ai-verify` launch was unavailable at runtime admission and was not retried.
  Tester: review F1-F3 and the caller-lock regression, especially idempotent release, handler timing, exception teardown
  and nested-guard ownership; rerun the complete unit suite and rely on the orchestrator's new full gate for WA5.
  STATUS: done
- orchestrator 2026-12-23 10:45: coder round 2 (Kimi, 1414c8ad) done. Two runs start in parallel on this commit plus
  this entry: tester round 2 (MiniMax M3), limited to F1-F3 and the `caller_lock` case, and the full gate
  `w6-team-a-f2`, which honours `accepted-diffs.txt`. F1 changes lock handling (concurrency), so it gets a tester
  review in addition to the gate.
- tester 2026-12-23 11:00 commit (this entry): reviewed the coder round 2 slice `1414c8ad` (F1-F3) independently and
  added the tests the F1 fix lacks (one new forked case, `caller_lock_idempotent`, and the successful-run half of the
  `console` case; the eleven existing cases are unchanged). Verdict: WA2, WA3, WA4 and WA6 PASS; WA1 FAIL on a new
  link break in the `sysother` backend (F4 below); WA5 PASS except for the full gate, whose report is still running.
  Evidence (everything below was run by me, in the foreground, one job, `ulimit -v 4000000`, `timeout`, `LC_ALL=C`,
  against the objects of the gate named in this Log, `~/dev/tochnog-factory/work/w6-team-a-f2/src`, the way
  `scripts/unit_tests.sh` does; the sources and the working directory are a scratch copy of the worktree under
  `~/dev/tochnog-factory/scratch/w6-team-a/`, so the worktree stays clean):
  - the whole unit suite (20 files) compiled and run: all pass (`rc=0`), `p3_lifecycle_test` with 12 forked cases.
  - mutation check of the two new assertions: removing the `data_locked` guard of `release_caller_data_lock()`
    (`sysposix.cc:120`) makes `caller_lock_idempotent` fail; removing the flush of `pri()` (`pri.cc:31`) makes the
    `console` case fail. Both assertions are live.
  - `g++ -std=gnu++17 -fsyntax-only -iquote . -Wall` on the test file: clean. `git diff --check`: clean. The test
    file stays ASCII.
  - differential link check for F4 (see below): the current `tn_run.o` against `sysother.o` does not link, the same
    link with the base `tn_run.cc` (`bf5c8a59`) links with `rc=0`.
  - WA2: the only `std::exit` left in the production sources is the one of `tn_error.h` in the default
    `exit_process` mode, which the CLI no longer uses; no `on_exit` registration is left; `main` (`tn.cc`) is only
    `return tn::run_main(argc, argv);`.
  - WA3: unchanged by this round; the embedded run stays byte-identical to the frozen C oracle for
    `elasti_poisson_illegal1` and `quad6_interface_vtk_error1` (the `oracle` case, run by me), and the rotation keeps
    its message, its generated input and its 3D status.
  - WA4: no worker thread and no `RunScope` survive a return, a fatal return, a rotation request or an arbitrary
    exception (the `exception` case starts 4 live pool threads and finds every one of them joined); the nested
    `RunGuard` is rejected and the outer guard stays active.
  - F1 itself: the release is idempotent (the flag guards it) and it runs before the error handler and before the
    context destroys its mutex; the boundary guard repeats it for arbitrary exceptions, for the rotation request and
    for the normal return. The docs of F2 (`error_path.md`, `error_exit_output.md`) now describe the new routes, and
    the F3 promise is true: `pri()` ends every message with `tn::out() << flush` (`pri.cc:31`), so the console bytes
    of a run are flushed before `run_main` returns; my `console` case pins it for a failed and for a successful run.
  Gate reports named in this Log: `~/dev/tochnog-factory/reports/w6-team-a-q1.txt` (quick, `c1c37c4b`): GATE PASS,
  clean build, audit rc=0. `~/dev/tochnog-factory/reports/w6-team-a-f1.txt` (full, `fb897a83`): the older GATE FAIL on
  exactly the two `rotate3d` error-path `.dat` files that the owner accepted in `d26521d5`
  (`odd/factory/accepted-diffs.txt`); its suite was 1996 OK / 0 FALLO, 226/226 runs, audit rc=0. The report of the
  full gate `w6-team-a-f2` (`546dc05f`, the commit under review) exists but has no verdict line yet: its build is
  `rc=0`, its suite is 1996 OK / 0 FALLO with 226/226 runs, its audit is `rc=0`, and the byte-identical compare of
  the 2181 corpus inputs is still running. "Full gate PASS" is therefore not claimed here. My commit only adds
  tests and this log entry on top of `546dc05f`, so the byte-identity verdict of that gate covers the same production
  code; after the F4 fix a new full gate is needed.
  Findings:
  - F4 (blocking, build): the `sysother` backend no longer links. `tn::release_caller_data_lock()` is declared in
    `run_context.h` and defined only in `sysposix.cc`, but `tn_run.cc` calls it unconditionally, and `sysother.cc`
    (the `SYS_FILE=sysother` default of `makefile:65` and of `makefile - Windows-Mingw64:30`, both of which link
    `tn_run.o`) does not define it. Evidence: `nm -C -u` on the current `tn_run.o` shows
    `U tn::release_caller_data_lock()`, and the link of the gate objects with `sysother.o` instead of `sysposix.o`
    fails with `undefined reference to 'tn::release_caller_data_lock()'`; the same link with the base `tn_run.cc`
    (`bf5c8a59`, before F1) ends with `rc=0`. The canonical `sysposix` build, the suite and the byte-compare are
    not affected. Fix inside the current allowed surfaces: make the release backend-neutral, i.e. declare the
    `data_locked` flag as an inline `thread_local` in `run_context.h`, implement `release_caller_data_lock()` in
    `run_context.cc` (the `sysother` and `syssgi` backends never set the flag, so the release is a no-op there) and
    let `sysposix.cc` use that flag; or add a no-op definition to `sysother.cc` and `syssgi.cc`, which widens the
    surfaces.
  - F5 (low, code): the release unlocks the mutex of `active_run()`, but the lock was taken on `current_run()`'s
    mutex and the `data_locked` flag does not record its owner. A caller that holds the legacy data lock of an outer
    context across `run_main` gets its flag cleared and the run's (never locked) mutex unlocked. It needs an
    embedding host that calls `parallel_sys_lock()` before `run_main`, which M19 is unlikely to do.
  - F6 (low, test): the coder's `caller_lock` case calls `tn::release_caller_data_lock()` by hand, so it pins the
    helper, not the boundary wiring: removing the guard of `run_once` would not make it fail. The wiring has no
    observable effect through the public interface (destroying a locked `std::mutex` is undefined but benign with
    glibc), so it cannot be pinned without a sanitizer build (TSan reports the locked destruction).
  STATUS: fail: WA1
- orchestrator 2026-12-23 11:05: tester round 2 (MiniMax M3, ef6a18cc) FAIL on WA1 because of F4 (`sysother` link
  break). Coder round 3 (Kimi):
  - F4: use the backend-neutral fix inside the current surfaces. Make `data_locked` an inline `thread_local` in
    `run_context.h`, put `release_caller_data_lock()` in `run_context.cc`, and have `sysposix.cc` use that flag. Prove
    that the gate objects link with `sysposix.o` and with `sysother.o`.
  - F5: record the owner. Have the flag name the context whose mutex was locked, and release only that context.
    Pin it with a forked case.
  - F6: no code. State in `embedded_lifecycle.md` that the boundary wiring is pinned only under a TSan build.
  The full gate `w6-team-a-f2` is still running on 546dc05f. The full gate reruns on the round 3 commit.
- coder 2026-12-23 11:14 commit (this entry): resolved F4-F6. `data_locked` is now a backend-neutral inline
  `thread_local` `RunContext *` in `run_context.h`, recording the context that acquired the legacy shared-data mutex.
  `release_caller_data_lock()` lives in `run_context.cc` and releases exactly that owner; `sysposix.cc` records and
  releases the same owner in normal lock/unlock and worker exception paths, while serial backends retain a null/no-op
  route. Added the forked `caller_lock_owner` case (an outer context locked across a failing `run_main`, with status,
  scope restoration, worker cleanup and outer-mutex release checked). Updated both lifecycle pages with the portable
  ownership route and the F6 limitation that the boundary wiring is pinned only under a TSan build.
  Evidence (all reported binaries used the exact `-D`/include flags of the gate; production was recompiled at the
  canonical `-O2`, tests at `-O0`, linked against `~/dev/tochnog-factory/work/w6-team-a-f2/src`, and run one job under
  `ulimit -v 4000000`, `timeout` and `LC_ALL=C`; initial ad-hoc links without those flags were discarded as evidence):
  - RED against the pre-round-3 production sources: the isolated `caller_lock_owner` case returned 1 with exactly the
    expected outer-owner release assertion failing. After the fix the same case returned 0.
  - `p3_lifecycle_test`: passed all 13 forked cases. The complete unit suite compiled and ran with `UNIT_SUITE_COUNT=20`
    and `UNIT_SUITE_RC=0`; every test passed.
  - full-program link checks against the gate objects passed with both `sysposix.o` and `sysother.o` (`rc=0`), and `nm -C`
    showed `tn::release_caller_data_lock()` defined in each linked binary. This directly covers F4.
  - `g++ -std=gnu++17 -fsyntax-only -iquote .` passed for `run_context.cc`, `sysposix.cc` and
    `tests/unit/p3_lifecycle_test.cc`; `git diff --check` passed and changed sources remain ASCII.
  Latest report named in this Log: `~/dev/tochnog-factory/reports/w6-team-a-f2.txt` is now GATE PASS on `546dc05f`
  (clean build, 1996 OK / 0 FALLO, 226/226 runs, audit rc=0, byte-identical compare rc=0 on 2181 inputs with the two
  accepted rotation diffs). That verdict predates this round-3 production change. I did not run a gate, the buffer audit,
  the validation suite or a new corpus comparison; a new full gate remains required and no new byte-identity PASS is
  claimed. Risk: item 4 (thread-local lock ownership and mutex release). The independent verifier launch was unavailable
  at runtime admission and was not retried. Tester: review F4-F6, owner-aware normal and exceptional unlock paths, the
  new RED/GREEN case and both backend links; rerun the unit suite and use the orchestrator's new full gate for WA5.
  STATUS: done
- orchestrator 2026-12-23 11:17: the full gate `w6-team-a-f2` (546dc05f) passed. Build clean; suite 1996 OK; 226/226
  runs; audit rc=0; output identical on 2181 inputs; the two rotate3d paths are reported as accepted. Coder round 3
  (Kimi, bdd4fdf0) is done. Tester round 3 (MiniMax M3) and the full gate `w6-team-a-f3` now run in parallel on this
  commit plus this entry. Tester scope: F4-F6 only. Check the owner-aware lock and unlock paths, the
  `caller_lock_owner` case, and the link of both backends (`sysposix` and `sysother`).
- tester 2026-12-23 11:29 commit (this entry): reviewed the coder round 3 slice `bdd4fdf0` (F4-F6) independently and
  added the test the owner-aware unlock path lacked (one new forked case, `caller_lock_owner_unlock`), plus a fix for
  a measurement race in the shared thread-count assertion; the thirteen existing cases keep their intent. The two
  lifecycle pages record the owner-aware unlock and the caller-lock contract.
  Evidence (everything below was run by me, in the foreground, one job, `ulimit -v 4000000`, `timeout`, `LC_ALL=C`,
  against the objects of the gate named in this Log, `~/dev/tochnog-factory/work/w6-team-a-f2/src`, the way
  `scripts/unit_tests.sh` does; the sources and the working directory are a scratch copy of the worktree under
  `~/dev/tochnog-factory/scratch/w6-team-a/`, so the worktree stays clean; the two production files this round
  changed were recompiled at the canonical `-O2` with the gate flags and linked with the rest of the gate objects):
  - the whole unit suite (20 files) compiled and ran: all pass (`UNIT_SUITE_COUNT=20`, `UNIT_SUITE_RC=0`),
    `p3_lifecycle_test` with 14 forked cases.
  - F4, the backend-neutral link, proven by me with a differential: the pre-fix objects of the coder round 2
    (`1414c8ad`, the commit that introduced F1) plus `sysother.o` do not link (`undefined reference to
    'tn::release_caller_data_lock()'`), while the round-3 objects plus `sysother.o` link (`rc=0`) and the round-3
    objects plus `sysposix.o` link (`rc=0`); `nm -C` shows `tn::release_caller_data_lock()` defined in both
    binaries. `tn::data_locked` is one TLS unique symbol (`readelf`: `TLS UNIQUE`), so the header keeps a single
    owner per thread across translation units. `run_context.o` is in the object list of `makefile` and of
    `makefile - Windows-Mingw64` (both use the `sysother` backend), so the release is defined in every build.
  - F5, the owner-aware paths: the coder's `caller_lock_owner` case and my new `caller_lock_owner_unlock` case are
    both live. Mutation checks: restoring the round-2 release (unlock the active run instead of the recorded owner)
    makes `caller_lock_owner` fail with exactly its owner assertion; restoring the round-2 unlock (unlock
    `current_run()`) makes my case fail with exactly its two assertions. The release is idempotent (the flag guards
    it) and the worker path releases the worker's own lock.
  - F6: `embedded_lifecycle.md` states that the boundary wiring is pinned only under a ThreadSanitizer build, and
    `run_context.md` describes the backend-neutral inline `thread_local` owner and the owner-aware unlock.
  - `g++ -std=gnu++17 -fsyntax-only -iquote . -Wall` on the test file: clean. `git diff --check`: clean. The changed
    sources and pages stay ASCII (no encoding change).
  Gate reports named in this Log: `~/dev/tochnog-factory/reports/w6-team-a-q1.txt` (quick, `c1c37c4b`): GATE PASS,
  clean build, audit rc=0. `~/dev/tochnog-factory/reports/w6-team-a-f1.txt` (full, `fb897a83`): the older GATE FAIL on
  exactly the two `rotate3d` error-path `.dat` files the owner accepted in `d26521d5`. The full gate
  `~/dev/tochnog-factory/reports/w6-team-a-f2.txt` (`546dc05f`, before the round-3 production change): GATE PASS
  (clean build, 1996 OK / 0 FALLO, 226/226 runs, audit rc=0, byte-identical compare rc=0 on 2181 inputs with the two
  accepted rotation diffs). The full gate `w6-team-a-f3`, which runs on the round-3 commit (`add359d2`), has no
  verdict line yet: its build is `rc=0`, its suite is 1996 OK / 0 FALLO with 226/226 runs and its audit is `rc=0`,
  while the byte-identical compare is still running. "Full gate PASS" is therefore not claimed here; the byte
  identity of the round-3 production change rests on the orchestrator's `w6-team-a-f3` run.
  Verdict:
  - WA1 PASS: `tn_run.h` and `tn.cc` are untouched by this round, `main` stays the boundary, and the CLI links in
    both backends again (the F4 break is gone, proven by the differential link above). The byte identity of the
    round-3 change is the orchestrator's `w6-team-a-f3` verdict, still running; my own evidence is the unit suite
    and the two backend links.
  - WA2 PASS: unchanged by this round; the only `std::exit` left in the production sources is the one of
    `tn_error.h` in the default `exit_process` mode, which the CLI no longer uses.
  - WA3 PASS: unchanged by this round; the f3 suite is 1996 OK / 0 FALLO and the frozen-output compare of the
    preceding gate was byte-identical on 2181 inputs.
  - WA4 PASS: no worker thread and no `RunScope` survive a return, a fatal return, a rotation request or an
    arbitrary exception; the thread-count assertion now tolerates the kernel's short window between a joined
    thread and its removal from `/proc/self/task`, and it still fails when a thread really survives (mutation
    proven below).
  - WA5 PASS for the unit tests and the audit (both run by me and by the gate: the audit exits 0 with unchanged
    counts); the full gate PASS is pending the `w6-team-a-f3` verdict, so it is not claimed.
  - WA6 PASS: `ProjectDocs/manual-developer/embedded_lifecycle.md` and the README index entry are present, and the
    two pages now describe the owner-aware unlock and the caller-lock contract.
  Findings:
  - F7 (low, code, not blocking): the boundary releases the recorded owner even when that owner is an outer
    context, so a host that took the legacy data lock before the call loses it during the call and its matching
    `parallel_sys_unlock()` afterwards becomes a spurious unlock. Evidence (scratch probe, run by me): the outer
    mutex is busy after `parallel_sys_lock()`, free after `run_main` returns, and glibc answers `0` to a further
    `pthread_mutex_unlock` of it (benign there: the mutex stays usable, as a separate probe shows; unlocking a
    mutex the thread does not own is undefined behavior by the standard). It needs an embedding host that locks
    across a call, which M19 is unlikely to do. Two ways out: the boundary could release only when the recorded
    owner is the run's own context (the run is the one that destroys the mutex), or the contract could state that
    the host must not unlock after the call. I added the second sentence to `embedded_lifecycle.md`; the choice is
    the orchestrator's.
  - F8 (low, test, fixed in this commit): the shared "no worker thread survives return" assertion had a
    measurement race, not a production defect: the kernel wakes the joiner before it removes the task entry, so a
    joined pool thread can still be listed in `/proc/self/task` for a short window. Evidence: 1 spurious failure in
    8 runs of the 14-case file (the `vtk` case, with 4 workers) and 0 in 8 runs of the coder's 13-case file, which
    uses the same assertion; the difference is the timing of the runs, not the case set. The assertion now reads the
    count again for up to 100 ms
    before it gives up, and a mutation (a detached thread that outlives the run) still makes it fail, so the
    guarantee is unchanged.
  STATUS: done
- orchestrator 2026-12-23 11:33: the full gate `w6-team-a-f3` (add359d2, the production code of bdd4fdf0) passed.
  Build clean; suite 1996 OK; 226/226 runs; audit rc=0; output identical on 2181 inputs; the two rotate3d paths are
  reported as accepted. Tester round 3 (fcee9a16) PASS. It changes only tests and docs, and the tester ran the whole
  unit suite. F7 is accepted as a documented host contract: the host must not unlock after the call. It goes back to
  M19 if a host locks across `run_main`. F8 is fixed. Team A is done; it merges into `port/integration`.
  Rounds: coder 3 (Kimi); tester 3 with MiniMax M3, after 2 Gemini attempts that gave no verdict; full gates 3 (f1 FAIL,
  resolved by the accepted list of L27; f2 PASS; f3 PASS).
