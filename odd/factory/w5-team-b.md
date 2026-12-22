# Wave 5, team B: P3.5 worker and material scratch, per-run worker pool

Branch `port/w5-team-b`, based on `port/integration`. Rules: `odd/factory/RULES.md`. Spec:
`odd/tasks/cpp-port-factory.md` T7g (S4, S7); plan: `ProjectDocs/manual-developer/p3_database_plan.md` (sections 1,
2.5, 3.2, 3.3, 4 row P3.5, 5, 6). Background: `run_context.md` (P3.1 worker propagation), `solver_state.md` (wave 4).
Line numbers in the plan predate waves 2-4: locate code by name.

Hard constraint: outputs stay byte-identical to the frozen C oracle on 2181 inputs (full gate), the CLI keeps its
stdout, stderr and exit status, `scripts/audit_db_buffers.py` exits 0. Tests never read Git history or a fixed
commit. Work in bounded chunks, commit after each, report progress in the Log.

## Unit

Plan section 3.3 is the target: "`RunContext` creates its pool, normal and exceptional teardown stop accepting work,
wait for scheduled workers, join them, and only then destroy database/cache/sink members. A fresh run therefore gets
fresh worker thread-local state."

1. **Pool ownership.** The worker pool in `sysposix.cc` has process lifetime today. Make it owned by the run context
   (a member of a new `tn::WorkerState` in `worker_state.h`, context member `worker`, or a pool member reached through
   it): created on first dispatch of a context, stopped and joined when the context is destroyed, in throw mode and
   on normal return. The CLI path keeps its `std::exit` semantics and exit status. Preserve the existing failure
   propagation (a worker failure surfaces after the other scheduled workers finish and locks are released). Keep
   `sysother.cc` (non-canonical backend) buildable.
2. **Per-thread scratch inventory.** For every `thread_local` in plan 2.5 (`polynom.cc`, `geometry.cc`, `mesh.cc`
   gravity cache `c_*`, `miscel.cc` `RecoveryFitCache`, `plasti_i.cc` model objects, `hypoplas.cc`/`hypo.c` bridge,
   `sysposix.cc` `in_worker`/`serial_depth`), classify in the page with evidence:
   (a) fully written before every read: stays as is;
   (b) carries a value from one use to the next (caches, model objects, switches): must not leak from one run into
   the next, on worker threads AND on the calling thread (which survives the context). Preferred mechanism: a run
   generation id in the context (monotonic, set at context construction); the cache stores the id and is invalidated
   when it differs. Do not reorder construction of the `plasti_i.cc` objects (plan: "retain their construction order").
   (c) run-context state misclassified as per-thread (plan: `stress_recovery_absolute`, `stress_recovery_post_pass`,
   `materi_ip_stress*`): move into `WorkerState` or the matching existing state struct, through
   `tn::current_run()`.
3. **C bridge.** `hypo.c` cannot call C++: the C++ side passes the owning run's values in, and no pointer into the
   context outlives the call. Do not change the invalid-porosity exit path (stage P3.8).
4. **Tests.** New `tests/unit/worker_state_test.cc`: defaults of a fresh context; two fresh contexts independent; a
   pool created by context 1 is joined when it is destroyed and context 2 gets new workers; a cache filled under
   context 1 is not served under context 2; failure-then-success: a worker `tn::fatal` in throw mode in context 1,
   then a successful dispatch in context 2. Existing worker tests (`tests/unit/*pool*`, `*worker*`) still pass; fix
   only their `RunScope`.
5. **Pages.** New `ProjectDocs/manual-developer/worker_state.md` (pool lifetime, the classification table, the
   generation mechanism, what stays for P3.8); update `run_context.md`; README index entry.

## Shared pattern (wave 5)

Team A renames the `initia.cc` globals (`ndim`, `nuknwn`, `*_indx`, ...) with a codemod that the orchestrator reruns
after your merge: keep using those names as they are now; do not touch their declarations. Team C converts strings in
`calcul.cc`/`input.cc`.

1. Run state moves into one struct in its own header inside `namespace tn`; member initializers only, no
   constructor logic, no `reset()`.
2. `run_context.h`: exactly one `#include` and one member line (plus pool teardown in `run_context.cc` if the member
   needs an explicit order: database/cache/sink members are destroyed only after the pool is joined).
3. Access through `tn::current_run().<member>`, one alias at function entry. Never bind a file-scope or `static`
   reference or pointer to context state.
4. Byte identity: keep evaluation order, the per-worker numerical ordering, and every message schedule. Check 1 and 4
   workers (`options_processors`).
5. Checks you may run yourself, one job, AGENTS.md limits: `g++ -std=gnu++17 -fsyntax-only -iquote . <file>.cc` on
   each file you change. After the orchestrator names a gate report in this Log, you may compile and run unit tests
   against the objects in `~/dev/tochnog-factory/work/<label>/src` the way `scripts/unit_tests.sh` does. Never report
   a test as passing unless you ran it.

## Allowed edit surfaces

sysposix.cc
sysother.cc
geometry.cc
polynom.cc
mesh.cc
miscel.cc (thread_local scratch and pool calls only; not the GiD exit handler nor `exit_tn`)
plasti_i.cc
hypoplas.cc
hypo.c
worker_state.h
run_context.h
run_context.cc
tn_error.h (only if the pool teardown needs it)
tochnog.h (declarations of the state you move only; never the record enum)
tests/unit/*.cc (new worker_state_test.cc; existing tests only to install a RunScope)
ProjectDocs/manual-developer/worker_state.md
ProjectDocs/manual-developer/run_context.md
ProjectDocs/manual-developer/README.md
odd/factory/w5-team-b.md

## Acceptance criteria

- WB1: the pool is owned by the run context, joined at its destruction (normal and throw mode); CLI unchanged.
- WB2: every plan 2.5 `thread_local` classified with evidence; class (b) cannot leak across contexts on worker or
  calling threads; class (c) moved.
- WB3: the C bridge receives the run's values; no context pointer outlives a call.
- WB4: unit tests (new and existing) pass; audit exits 0 (count changes explained); full gate PASS.
- WB5: page and README index present.

## Log

- coder 2026-12-22 22:30 commit fc841ae9: Progress: per-run pool ownership, generation, locking and teardown are
  committed; permitted syntax checks passed for sysposix.cc, sysother.cc and run_context.cc. The scratch/cache and
  C-bridge slice is implemented and its changed C++ files pass the same checks. Remaining: worker_state tests,
  classification documentation and final review; estimate two more bounded work slices. No gate report is named yet.
- coder 2026-12-22 22:36 commits fc841ae9, 3f087cac, 9abb3dbb: Implemented the context-owned pool with normal,
  exceptional and failure teardown; per-run locking/counters and shared stress storage; generation-invalidated
  geometry/gravity/recovery caches; ordered plastic TLS reconstruction; and the generation-only C bridge with pointer
  cleanup. Added worker_state_test.cc for defaults, independence, join/fresh-worker evidence, cache invalidation and
  failure-then-success. Added worker_state.md, updated run_context.md and the developer README. Every changed C++ file,
  including the new test, passed the permitted g++ -fsyntax-only check; git diff --check passed and source encodings
  were preserved. No gate report is named in this Log, so no unit test was run and no audit, byte-identity or full-gate
  PASS is claimed. hypo.c received no C compile check because the unit permits only the listed C++ syntax checks.
  The independent concurrency verifier was unavailable; the tester should review the legacy-name accessor macros,
  pool/failure lifetime and C bridge, then run WB4 through the orchestrator gate.
  STATUS: done

- orchestrator 2026-12-22: quick gate `w5-team-b-q1` PASS on 6913cb9c (clean build; audit rc 0, counts unchanged:
  array_* 1639, db 2478, ok 3507, REVIEW 20, skip 662, unresolved 274). Report:
  ~/dev/tochnog-factory/reports/w5-team-b-q1.txt. Quick skips suite and unit tests; the full gate runs them. Tester
  round 1: review WB1-WB5 on `port/integration..HEAD`. This unit changes thread lifetime (pool join, thread_local
  invalidation), so besides the review: build and run `worker_state_test` and the existing worker/pool tests against
  the gate objects in ~/dev/tochnog-factory/work/w5-team-b-q1/src as scripts/unit_tests.sh does, and once more with
  ASan/UBSan (AGENTS.md: `ASAN_OPTIONS=hard_rss_limit_mb=4000:detect_leaks=0`, no `ulimit -v`), one job, scratch
  under ~/dev/tochnog-factory/scratch/w5-team-b. Check that the generation mechanism really covers the calling
  thread, not only fresh workers.
  STATUS: handed to tester

- tester 2026-12-22 23:05 (review of fc841ae9..9abb3dbb on port/integration..HEAD): reviewed the diff
  independently. Encodings preserved (miscel.cc/hypoplas.cc are UTF-8 at both base and HEAD, no non-ASCII bytes in
  the diff), git diff --check clean, every edit within the allowed surfaces. Compiled and ran the worker/pool unit
  tests against the quick-gate objects in ~/dev/tochnog-factory/work/w5-team-b-q1/src exactly as
  scripts/unit_tests.sh does (same UT_FLAGS/UT_LIBS reconstructed from the build log): worker_state_test 17 passed /
  0 failed (rc 0); run_context_test passed; error_path_test ABORTED (rc 134); p3_worker_failure_test ABORTED
  (rc 134). Both aborts print "Tochnog programming error: no active run context." followed by "terminate called
  after throwing an instance of 'tn::fatal_error'". Root cause: sysposix.cc parallel_sys_unlock() (line 222) now
  locks through tn::current_run().worker.data_mutex, but the worker failure handler (pool_worker catch, lines 78-82)
  calls parallel_sys_unlock() after the RunScope installed at line 75 has already been destroyed by exception
  unwinding, so current_run() finds no active context, tn::fatal(1) throws fatal_error inside the std::thread body
  and std::terminate aborts the process. The coder's new worker_state_test does not catch this because its
  failing_worker calls tn::fatal(31) without holding the data lock (data_locked stays false, so no unlock runs in
  the catch). worker_state_test also passed under ASan/UBSan (sysposix.cc and run_context.cc recompiled with
  -fsanitize=address,undefined -fno-omit-frame-pointer -g -O1, ASAN_OPTIONS=hard_rss_limit_mb=4000:detect_leaks=0,
  no ulimit -v): 17/17, no sanitizer findings, so the new normal/exceptional teardown is memory-safe. The generation
  mechanism does cover the calling thread: RunCache<T> (geometry/mesh/miscel), plastic_thread_state (plasti_i.cc)
  and hypo_set_run (hypo.c) all key on worker.generation per thread, and worker_state_test exercises the generic
  RunCache on the surviving calling thread. Verdicts: WB1 FAIL (throw-mode failure propagation and lock release
  broken); WB2 PASS; WB3 PASS; WB4 FAIL (existing worker/pool tests fail; the audit and full gate are the
  orchestrator's gates — the quick gate audit was rc 0 with unchanged counts); WB5 PASS. The full gate will fail on
  error_path_test and p3_worker_failure_test.
  STATUS: fail: WB1, WB4 (error_path_test and p3_worker_failure_test abort on a null run context in
  parallel_sys_unlock after the worker RunScope is unwound)

- orchestrator 2026-12-22: tester findings accepted (WB1, WB4): on a worker failure, `parallel_sys_unlock` runs after
  the worker's `RunScope` is unwound and aborts on a null run context; `error_path_test` and
  `p3_worker_failure_test` fail. Coder round 2: fix the ordering so failure propagation and lock release work
  without an active context on that path (or keep the scope alive until the unlock), keep the CLI path unchanged,
  make both tests pass, and add a regression check for the failing order to `worker_state_test`. You may build and
  run the unit tests against ~/dev/tochnog-factory/work/w5-team-b-q1/src objects plus your changed files, as the
  tester did (one job, AGENTS.md limits).
  STATUS: handed to coder

- coder 2026-12-22 23:04 commit 015eb9d2: Fixed WB1/WB4 by keeping each worker RunScope installed through
  exception cleanup and parallel_sys_unlock. Strengthened worker_state_test so the failing worker holds data_mutex
  and the caller verifies that the lock is released. Reproduced the pre-fix rc 134 abort in error_path_test,
  p3_worker_failure_test and the strengthened regression. After rebuilding only sysposix.o against the q1 objects,
  worker_state_test passed 18/18, error_path_test passed, p3_worker_failure_test passed 15/15 and run_context_test
  passed, all rc 0. Both changed C++ files passed the permitted syntax checks; git diff --check passed and source
  encodings stayed ASCII. No new gate or audit was run; the latest gate report remains w5-team-b-q1 (quick PASS).
  The independent verifier was unavailable at admission, so the tester should rerun WB4 and the full gate.
  STATUS: done

- orchestrator 2026-12-22: full gate `w5-team-b-f1` PASS on e71dce68 (`port/integration` merged in; suite and unit
  tests pass, including `error_path_test`, `p3_worker_failure_test` and `worker_state_test`; output identical on 2181
  inputs; audit counts unchanged). The tester's two blockers were rechecked by this gate (correction bound: recheck
  limited to the blockers). Report: ~/dev/tochnog-factory/reports/w5-team-b-f1.txt. Merged into `port/integration`.
  STATUS: merged
