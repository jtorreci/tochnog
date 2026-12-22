# Team B: P2 + P4, single error path and std::thread

Branch `port/team-b`, based on `port/integration`. Rules: `odd/factory/RULES.md`. Spec: `odd/tasks/cpp-port-factory.md`
T4 (S4, S7); plan: `ProjectDocs/MILESTONES_MIO.md` Part 2, M15 P2 and P4. P2 and P4 are one unit because worker
threads call `exit()` today (`sysposix.cc` around line 150): an exception must never escape a thread.

## Unit

1. **Error type.** Add `tn_error.h` with a namespace `tn` holding one exception type that carries the exit status
   (for example `struct exit_request { int status; };` or a class derived from `std::exception`). Document the
   choice.
2. **Single error path.** Every place that ends the program on an error (`exit_tn_on_error`, `db_error`, and the
   other `exit(...)` calls in the `.cc` files) throws that type instead of calling `exit()`. `main()` (`tn.cc`)
   catches it, runs what `exit()` used to run (stdio flush, the `exit_tn` path where it applied) and returns the
   same status. Messages, their order, files written before the error, and exit codes must stay byte-identical.
   Keep the `exit()` calls that are not errors only if converting them would change behaviour; list them.
3. **Threads.** Replace the pthread pool in `sysposix.cc` with `std::thread`, `std::mutex` and
   `std::condition_variable` (same number of workers, same work distribution, same `parallel_sys_*` interface).
   A worker that hits an error stores it (`std::exception_ptr`), and the main thread rethrows it after the
   workers stop, so the error path of item 2 also works inside parallel loops. Remove the `pthread.h` shim and
   the pthread link flag if nothing else needs them. Check whether `sysother.cc` / `syssgi.cc` are still built;
   if they are dead, report it in the log (do not delete them in this unit).
4. Developer manual page `ProjectDocs/manual-developer/error_path.md` (new, plus README index): the exception
   type, where it is thrown and caught, the thread rule, and the remaining `exit()` calls with the reason.
5. Tests: inputs that end in an error (wrong keyword, failing `db_error`, an error inside a parallel loop with
   `control_parallel` or the equivalent option) whose stdout and exit status must not change.

## Allowed edit surfaces

tn_error.h
tn.cc
*.cc (only the error-exit sites, for item 2)
sysposix.cc
pthread.h
tochnog.h (declarations only)
scripts/build_safe.sh (link flags and new test registrations only)
validation-suite/test-2026/
tests/unit/
ProjectDocs/manual-developer/error_path.md
ProjectDocs/manual-developer/README.md
odd/factory/team-b.md

## Acceptance criteria

- B1: no `exit()` call remains on an error path, except the listed ones with their reason.
- B2: an error inside a parallel loop ends the program with the same message and status as before, and no
  exception escapes a thread.
- B3: the pthread shim is gone, or the log says why it stays.
- B4: full gate PASS (suite, unit tests, audit, byte-identical outputs).
- B5: developer page, README index and the new tests present.

## Log

- coder 2026-12-22 12:22 commit d5bf055a: Round 1 source audit of the base; stopped before source edits.
  `print_vt.cc:136-187` buffers the VTK header and node coordinates before the fatal branch at line 216.
  `quad6_interface_vtk_error1.dat` reaches that branch. `exit()` does not destroy the automatic
  `ofstream`; an exception unwinding to `main()` does, flushing bytes the frozen run leaves buffered.
  The baseline collector records the VTK file even on failure. The tester should compare its bytes,
  not just the diagnostic and status, after stream lifetime changes are authorized. Also audit
  `incremental.cc:250-270`, where an open results stream spans a call to a fatal helper.
  The canonical build selects `sysposix`; `sysother` and `syssgi` are still selectable in the legacy
  makefile. No code candidate or gate report this round.
  STATUS: blocked: needs print_vt.cc outside the error-exit sites because exception unwinding would flush VTK bytes that the frozen C line leaves buffered
- orchestrator 2026-12-22 commit (this entry): decision on the blocker above. Keep the command-line behaviour
  byte-identical by NOT unwinding in command-line mode. Add one fatal-error entry point (for example
  `[[noreturn]] void tn::fatal(int status)` in `tn_error.h`) and route every error exit through it (`exit_tn_on_error`,
  `db_error`, the direct `exit(...)` error sites, the worker threads). In command-line mode it calls `exit(status)`
  exactly as today, so streams and files behave as in the frozen C line. A process-wide switch (for example
  `tn::set_error_mode(tn::error_mode::throw_exception)`, default `exit_process`) makes it throw `tn::fatal_error`
  instead; only a future embedding (M19) turns it on, and then partial files may differ, which is acceptable for
  that new mode. Worker threads: in throw mode a worker stores the exception (`std::exception_ptr`) and the main
  thread rethrows after the workers join; in exit mode they keep calling `exit()`. Do not edit `print_vt.cc`.
  Add a C++ unit test in `tests/unit/` that sets throw mode and checks that `tn::fatal` throws with the status,
  and one that checks the default mode. The P4 `std::thread` part of the unit stays as written.
  STATUS: decision for round 2
- orchestrator 2026-12-22 commit (this entry): the round 2 coder committed `2d473339` (tn::fatal in tn_error.h,
  58 .cc error sites, std::thread pool in sysposix.cc, tests/unit/error_path_test.cc, fatal_unknown_keyword_error1,
  error_path.md) without a coder log entry. Orchestrator review: every .cc change replaces `exit(...)` by
  `tn::fatal(...)` plus the include; `print_vt.cc` untouched; no file re-encoded. Quick gate PASS on `2d473339`
  (report `~/dev/tochnog-factory/reports/team-b-q2.txt`). The tester reviews B1-B5; the full gate runs after the
  tester.
  STATUS: handed to tester
- tester 2026-12-22 12:47 commit (this entry): Reviewed `d5bf055a..2d473339` independently.
  B1 PASS: 53 files contain only the include and mechanical `exit` to `tn::fatal` replacement; the remaining
  production `.cc` exits are the documented success paths and the intentionally untouched `print_vt.cc` branches.
  B2 PASS by code review and direct probes of the q2 binary: `pool_nested_exit_error1` returned 1 with its expected
  diagnostic, and worker exceptions are captured or terminate through CLI `exit` as selected. Added unit coverage
  for the default mode, mandatory throwing at status zero, CLI worker exit status, and pool reuse after propagation.
  B3 PASS: `pthread.h` is deleted and `sysposix.cc` uses the standard thread/mutex/condition-variable pool.
  B4 has no PASS verdict yet: the latest report named in this Log,
  `~/dev/tochnog-factory/reports/team-b-q2.txt`, is quick-only GATE PASS at `2d473339` (clean build and audit;
  suite and unit tests explicitly skipped). The full gate remains for the builder, and the new unit assertions have
  not run under the protocol override. B5 PASS: developer page, README index, validation input and unit test exist.
  Direct `quad6_interface_vtk_error1` comparison against the frozen oracle passed for normalized stdout, status and
  every generated file, including the zero-byte VTK file. `fatal_unknown_keyword_error1` returned 1 with its marker.
  STATUS: done
- orchestrator 2026-12-22 commit (this entry): full gate PASS on `97c4b094` (report
  `~/dev/tochnog-factory/reports/team-b-f1.txt`): clean build, suite and unit tests (including the tester's new
  worker regression tests), audit 0, outputs identical to the frozen C oracle on all 2181 inputs. B4 PASS. Unit
  complete; merged into `port/integration`.
  STATUS: done
