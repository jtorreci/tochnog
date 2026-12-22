# Wave 2, team C: P7, small enums to `enum class`

Branch `port/w2-team-c`, based on `port/integration`. Rules: `odd/factory/RULES.md`. Spec:
`odd/tasks/cpp-port-factory.md` T7 (S4, S7); plan: `ProjectDocs/MILESTONES_MIO.md` Part 2, M15 P7.

## Unit

The record enum (`tochnog.h`, the big block starting at line 141, ending at `LAST_DUMMY`) stays plain integers:
its values index arrays and are stored in `.dbs`. Never touch it.

1. Inventory every other enum block in the sources (about 9: e.g. the version enum in `tochnog.h` line 70,
   `area.cc` FACE_*, `plasti_i.cc` `Num_pl_model`, `Integration_scheme`, `Tskh_mode`, ...).
2. Convert to `enum class` (with an explicit underlying type when values are stored or compared as integers) the
   blocks where that is a clear gain: the values are used as names, not as array indices or loop counters. Where a
   block is used as indices or in arithmetic (the version enum is likely one: `MVERSION` sizes arrays and loops run
   over versions), do NOT force it: leave it plain, or at most give it a name and an underlying type, and record why.
   No cast soup: if a conversion needs casts at many sites, skip it and say so.
3. Developer page `ProjectDocs/manual-developer/small_enums.md` (new, plus README index): the inventory, what was
   converted, what was kept and why.

## Allowed edit surfaces

tochnog.h (small enum blocks only; never the record enum)
*.cc (enum declarations and their uses only)
*.h (enum declarations and their uses only)
ProjectDocs/manual-developer/small_enums.md
ProjectDocs/manual-developer/README.md
odd/factory/w2-team-c.md

## Acceptance criteria

- WC1: inventory complete; each block converted or kept with a reason.
- WC2: record enum untouched (values and order).
- WC3: full gate PASS.
- WC4: developer page and README index present.

## Log

- coder 2026-12-22 14:13 commit pending: Inventoried project and vendored enum declarations; identified face kinds and Tskh mode as scoped-enum candidates, while indexed and integer-facing enums remain plain. Remaining: convert candidates, document every block, and run non-build checks; estimate 15 minutes. Gate execution remains with the orchestrator.
  STATUS: in progress

- coder 2026-12-22 14:15 commit 250609de: Converted local prism-face and Tskh mode labels to scoped enums; inventoried all project and vendored enum blocks and indexed the developer page. Static checks: `git diff --check` passed; `tochnog.h` byte-identical to base; label counts and active scoped references checked; source bytes preserved with before/after `file` reports. The first static-check script failed because it assumed ASCII; the corrected Latin-1 inspection passed. Independent verifier admission was unavailable; tester should independently review face call sites, Tskh comparisons, the complete inventory, source encoding and frozen output. No gate report is named in this Log; clean build, suite, audit and byte-identical output remain for the orchestrator's gate.
  STATUS: done

- orchestrator 2026-12-22 commit (this entry): reviewed `250609de` (area.cc `PrismFace`, plasti_i.cc Tskh mode to
  `enum class`; encodings unchanged; record enum untouched). Quick gate queued as `w2-team-c-q1`.
  STATUS: queued for quick gate
- orchestrator 2026-12-22 commit (this entry): quick gate PASS (report `~/dev/tochnog-factory/reports/w2-team-c-q1.txt`).
  Tester round 1: review WC1-WC4 (the full gate runs after the tester).
  STATUS: handed to tester
