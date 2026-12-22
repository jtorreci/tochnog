# Wave 2, team D: P3 plan on paper, `Database` and run context

Branch `port/w2-team-d`, based on `port/integration`. Rules: `odd/factory/RULES.md`. Spec:
`odd/tasks/cpp-port-factory.md` T7 (S4); plan: `ProjectDocs/MILESTONES_MIO.md` Part 2, M15 P3 (and M19, which
needs a second run in the same process).

## Unit

P3 is the core of the port and touches almost every file, so it is implemented in stages in wave 3. This unit is
the plan, on paper, read from the code (cite `file:line`).

1. Inventory the global state: the database storage and administration arrays (`int_data`, `dbl_data`,
   `max_index`, `name`, `type`, `data_length`, ...), the ~42 `extern` declarations in `tochnog.h`, and the
   file-scope `static` / global variables in every `.cc` that carry state between calls or between runs (not
   constant tables). Classify each: database, run context (time step, flags, counters), per-thread scratch,
   constant table, cache.
2. Propose the target shape in modern procedural C++: a `Database` object (storage as `std::vector`, dense layout
   kept), a `RunContext` for the rest, and how code reaches them (a current-context pointer first, explicit
   parameters later). Address threads (`sysposix.cc` pool from P4), the error path (`tn::fatal` from P2) and the
   output sink (P6).
3. A staged migration plan: stages small enough for one team each, the order, what each stage touches, how each keeps
   outputs byte-identical, and how a second run in the same process is tested (reset vs fresh objects).
4. Risks to byte-identical output (initialisation order, memory reuse, uninitialised reads that today happen to be
   zero) and how to detect them (ASan/UBSan builds per AGENTS.md).

Deliverable: `ProjectDocs/manual-developer/p3_database_plan.md` (new, plus README index). Paper only: no source edits.

## Allowed edit surfaces

ProjectDocs/manual-developer/p3_database_plan.md
ProjectDocs/manual-developer/README.md
odd/factory/w2-team-d.md

## Acceptance criteria

- WD1: inventory with `file:line` for every stateful global, classified.
- WD2: target shape and staged plan, each stage with its surfaces and its byte-identity check.
- WD3: risks and detection.
- WD4: developer page and README index present.

## Log

- coder 2026-12-22 14:23 commit d550ddda: Inventory checkpoint: audited all 127 production `.cc` files, the `tochnog.h` extern blocks, database ownership, worker/error lifecycles, and function-static state; 46 production files need inventory entries. The read-only exploration subagent failed before returning evidence, so the audit continued inline. Remaining: write the target architecture and staged plan, check WD1-WD4, and commit the final page; one drafting pass and one verification pass remain.
  STATUS: in progress: drafting and verification remain
- coder 2026-12-22 14:34 commit 945859ba: Added `ProjectDocs/manual-developer/p3_database_plan.md` and its README index entry. The page inventories all 127 production `.cc` files with cited classifications, distinguishes the stale `npoint` extern, defines `Database`/`RunContext` ownership and worker/error/P6 integration, gives ten staged migration units, a second-run acceptance matrix, and sanitizer/byte-identity risks. Structural checks passed: 46/46 state-bearing files cited, 81/81 no-state files listed with no overlap, 133 citations resolve, `git diff --check` clean, and native assess is passive (structural readback only). The writer subagent also failed, so drafting completed inline. No builds, tests, tochnog runs, or gate were run because this is paper only and the orchestrator owns gates; no gate report is named in this Log yet. Tester: review WD1-WD4 against the cited source and the lifecycle/reset claims.
  STATUS: done

- orchestrator 2026-12-22 commit (this entry): coder delivered `945859ba` (plan, 216 lines). Paper only: no code
  gate applies. Launcher accounting lost (L14), backfilled. Tester round 1: review WD1-WD4, spot-checking the
  `file:line` citations against the code and whether each stage is small, ordered and byte-identity-checkable.
  STATUS: handed to tester

- tester 2026-12-22 14:40 reviewed commit 945859ba (base d550ddda; log entry committed separately): no gate report is named in this Log, and none applies to a paper-only unit, so the verdict rests on an independent source audit, not on a gate. Two independent scans of all 127 production `.cc` files (namespace-scope definitions at column 0 and function-local non-const `static` / `thread_local`) flagged 44 state-bearing files; every one is in the page's 46, and the 81-file no-state list matches the scans with no overlap. Every `file:line` citation in the page resolves, and the spot checks of the grouped blocks (`database.cc:32-58`, `initia.cc:25-165`, `input.cc:31-54`, `sysposix.cc:28-58`, `mpc.cc:111-137`, `polynom.cc:36-107`, `so_bicg.cc:23-114`, `tn_error.h:20-36`, `error_path.md`) hold against the code. Two findings, neither failing: (1) `initia.cc:168-184` cites one line past the end of `initialize()` (ends at 183); (2) `tochnog.h:2196` declares `ei_indx`, a second stale `extern` never used in any `.cc`, while section 1 names only `npoint`. Observation for wave 3 (P3.1/P3.5): the pool at `sysposix.cc:53-58` is process-lifetime on purpose because `std::exit` may run on a worker; the plan moves pool ownership into `RunContext` and joins workers on teardown, but does not say how teardown behaves in `exit_process` mode when the exiting thread is itself a worker (no destructor may run there, or the join deadlocks). No test was added: the unit changes no behaviour, its allowed surfaces exclude `tests/unit/`, `validation-suite/` and `scripts/build_safe.sh`, and the structural checks used here (citation resolver, global-state scanner) live in `$HOME/dev/tochnog-factory/scratch/team-d/`. Verdicts: WD1 PASS (46 state files classified with `file:line`, 81 no-state files, note on `ei_indx`), WD2 PASS (target shape; ten stages, each with surfaces and byte gate), WD3 PASS (ten risks with ASan/UBSan and A/B/A detection per AGENTS.md), WD4 PASS (page present, ASCII, README indexed).
  STATUS: done
- orchestrator 2026-12-22 commit (this entry): tester verdict WD1-WD4 PASS with two minor findings, fixed directly in
  the page: `initia.cc:168-183` range, and `ei_indx` (`tochnog.h:2196`) listed as a second stale `extern`. Paper-only
  unit complete; merged into `port/integration`. The tester's worker-pool observation (process-lifetime pool because
  `std::exit` may run on a worker) is input for wave 3.
  STATUS: done
