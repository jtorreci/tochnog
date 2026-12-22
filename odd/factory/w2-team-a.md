# Wave 2, team A: P5 + P6 (record table), the record name table as static data out of `database.cc`

Branch `port/w2-team-a`, based on `port/integration`. Rules: `odd/factory/RULES.md`. Spec:
`odd/tasks/cpp-port-factory.md` T7 (S4, S7); plan: `ProjectDocs/MILESTONES_MIO.md` Part 2, M15 P5 and P6.

## Unit

`db_initialize()` in `database.cc` (lines 158-10846 at `96758581`) fills the record administration (`name[X]`,
`type[X]`, `data_length[X]`, `fixed_length[X]`, `data_class[X]`, ...) with about 10 700 lines of statements, 1782 of
them `strcpy( name[X], "..." )`.

1. Move the record table out of the storage engine into its own translation unit (for example `db_records.cc` with
   a small header), so `database.cc` keeps only storage and access. This is the "split `database.cc`" part of P6.
2. Make the record names static data: a constant table (for example an array of `{ record, "name" }` entries, or
   `constexpr` data) that `db_initialize()` copies from, instead of 1782 `strcpy` calls. Keep `name[]`'s type and
   contents identical at run time (other code reads it), unless changing its type is trivial and safe; record the
   choice in the developer page. Values that depend on run-time data (`ndim`, `nuknwn`, dof arguments) stay
   computed at run time.
3. Run-time state after `db_initialize()` must be identical: every field of every record, in the same order of
   assignment where order matters (later assignments overriding earlier ones). Record enum values do not change.
4. `scripts/audit_db_buffers.py` parses `type[X] = ...;`, `data_length[X] = expr;`, `fixed_length[X] = ...;` from
   `database.cc`: teach it the new location/format so it still exits 0 with the same counts
   ("verdicts: REVIEW 20, ok 3501, skip 662, unresolved 277").
5. Developer page `ProjectDocs/manual-developer/record_table.md` (new, plus README index): where records are
   declared now, how to add a record (replacing the old instructions, including the `tochnog.h` enum rule in
   `AGENTS.md`), what stays computed at run time.

Work in bounded chunks and commit after each; a long run is expected. Report progress in the Log.

## Allowed edit surfaces

database.cc
db_records.cc
db_records.h
tochnog.h (declarations needed by the split only; never the record enum order or values)
scripts/build_safe.sh (file lists only)
makefile*
Makefile*
scripts/audit_db_buffers.py
ProjectDocs/manual-developer/record_table.md
ProjectDocs/manual-developer/README.md
AGENTS.md (the "New record enums" build note only, if the procedure changes)
odd/factory/w2-team-a.md

## Acceptance criteria

- WA1: `db_initialize()`'s record definitions live outside `database.cc`; `database.cc` is the storage engine.
- WA2: no `strcpy` fills record names; names come from static data.
- WA3: audit exits 0 with the same counts.
- WA4: full gate PASS (suite, unit tests, audit, byte-identical outputs on 2181 inputs).
- WA5: developer page and README index present.

## Log
- coder 2026-12-22 14:27 commit b9c07a53: moved the record definitions out of `database.cc` into
  `db_records.cc`/`db_records.h`; literal names are an ordered 1776-entry `constexpr` table and generated dof
  names remain run-time code. Updated both makefiles, the audit parser, `AGENTS.md`, and the developer page/index.
  This is one mechanical split commit; no implementation slices remain. C++17 syntax and `git diff --check` PASS.
  An isolated old/new probe compared all administration arrays, complete name buffers, indices, and dof labels:
  byte-identical in five scenarios (default, 3D derivatives, 2D beam rotation, all run-time dof-name branches,
  and the alternate history-name variant), 522568 bytes per scenario. `python3 scripts/audit_db_buffers.py`
  exited 0 with the required counts (`REVIEW 20, ok 3501, skip 662, unresolved 277`). WA1, WA2, WA3, and WA5
  have coder evidence. WA4 awaits the orchestrator: no gate was run under the protocol override and this Log
  names no gate report. Tester: review `d550ddda..b9c07a53`, especially assignment/override order, generated
  names, both build lists, and encoding; use the latest gate report when the orchestrator adds its path here.
  STATUS: done

- orchestrator 2026-12-22 commit (this entry): the launcher lost this run's accounting (orchestrator edit, L14);
  the work was committed. Quick gate queued as `w2-team-a-q1` on this commit.
  STATUS: queued for quick gate
- orchestrator 2026-12-22 commit (this entry): quick gate PASS (report `~/dev/tochnog-factory/reports/w2-team-a-q1.txt`;
  clean build, audit 0). Tester round 1: review WA1-WA5 on `port/integration..HEAD`; the full gate runs after.
  STATUS: handed to tester

- tester 2026-12-22 14:48 commit (this entry): round 1 review of `d550ddda..b9c07a53`. Independent diff of the
  old `db_initialize()` body against `db_records_initialize()` plus `kRecordNames`: the 1776 literal name
  assignments are the old sequence in the same order, including the three repeated records whose last value wins
  (`MATERI_DISPLACEMENT`, `GROUP_INTERFACE_MATERI_PLASTI_MOHR_COUL_DIRECT`, `NODE_REMESH_ALLOWED`); the other
  6137 statements are identical and in the same order, so hoisting the names ahead of the metadata cannot change
  the final state (no statement between them reads a name); the three run-time `name[idat]` fills (`basename`,
  `str`, 2D `rotx`/`roty`) stay run-time. `database.cc` has no `strcpy` on `name`; `tochnog.h` is untouched; the
  three sources and the test are ASCII (no encoding damage); `git diff --check` clean; only allowed files
  changed in the coder commit. Added `tests/unit/record_table_test.cc` (42 checks: 1773 distinct literal names,
  last-wins names, blank filler for unnamed records, metadata of moved definitions and of appended records,
  administration defaults, `db_number` lookups, generated `temp`/`dens`/`pres_gradx` and `xtemp..ttemp` names
  with `dof_label`, 2D `rotx`/`roty`, re-initialisation). Linked by hand against the objects of the quick-gate
  build (`w2-team-a-q1/src`, same sources as HEAD): 42 passed, 0 failed; the same test linked against a copy
  of `db_records.cc` with `temp` renamed to `tempt` fails on the generated names (RED observed). Not through
  `scripts/unit_tests.sh` (runner), so the full gate is the first official run of this test. Audit run locally
  on the worktree: exit 0, `REVIEW 20, ok 3501, skip 662, unresolved 277`. Verdicts: WA1 PASS, WA2 PASS,
  WA3 PASS, WA5 PASS; WA4 not yet provable: the latest gate report in this Log is the quick gate
  `~/dev/tochnog-factory/reports/w2-team-a-q1.txt` (build and audit on `527f4734`, PASS); no full gate
  report is named here, so WA4 (suite, unit tests, 2181 byte-identical outputs) waits for the full gate.
  Observation outside this unit: about fifty `ProjectDocs/manual-developer/<keyword>.md` pages still cite
  `database.cc` line numbers for record registrations; `record_table.md` replaces the procedure, those pages
  were not in the allowed surfaces.
  STATUS: done
- orchestrator 2026-12-22 commit (this entry): full gate PASS (report `~/dev/tochnog-factory/reports/w2-team-a-f1.txt`):
  clean build, suite and unit tests (including the record-table pins), audit 0 with the frozen counts, identical
  outputs on 2181 inputs. WA4 PASS. Unit complete; merged into `port/integration`. Advisory kept: older pages cite
  `database.cc` line numbers for record registrations (now in `db_records.cc`).
  STATUS: done
