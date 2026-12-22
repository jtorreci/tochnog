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

