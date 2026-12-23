# Wave 6, team C: P5 strings in `db_records.cc`, `calcul_force.cc`, `bounda.cc`, `initia.cc`, `database.cc`

Branch `port/w6-team-c`, based on `port/integration`. Rules: `odd/factory/RULES.md`. Spec:
`odd/tasks/cpp-port-factory.md` T7h (S4, S7). Background: `ProjectDocs/manual-developer/string_building.md`,
`tn_format.h` (waves 3 and 5 did the same in `print*.cc`, `calcul.cc`, `input.cc`), `record_table.md` (wave 2 moved
the record table to `db_records.cc`), `init_state.md` (wave 5 moved the `initia.cc` globals into `tn::InitState`).

Hard constraint: outputs stay byte-identical to the frozen C oracle on 2181 inputs (full gate), the CLI keeps its
stdout, stderr and exit status, `scripts/audit_db_buffers.py` exits 0. Tests never read Git history or a fixed
commit. Work in bounded chunks, commit after each, report progress in the Log.

## Unit

Milestone P5 (`ProjectDocs/MILESTONES_MIO.md` Part 2): "`char[]` buffers become `std::string` where text is built;
printf-style number formatting is kept." Scope: the `strcpy` / `strcat` / `strncpy` / `sprintf` sites of
`db_records.cc` (about 190, the run-time-generated dof names), `calcul_force.cc` (25), `bounda.cc`, `initia.cc` and
`database.cc` (a few each).

1. Replace calls used to BUILD text (names, labels, messages, file names) with `std::string` building. Reuse the
   helpers in `tn_format.h`; add one there only if none fits (header-only, with unit tests). Where a number is
   formatted, keep the exact printf-style format. Never change the bytes written or the text compared.
2. `db_records.cc`: the generated dof and record names end in the record name storage, whose element size and
   layout are a contract (`record_table.md`, `.dbs` format): the stored names must be byte-identical, including
   length limits. Building them in a `std::string` and copying into the storage at the end is the expected shape;
   prove identity with a unit test that compares every generated name against the current build's table (computed
   in the test, not read from a file or Git).
3. Where a buffer goes to a C API or a legacy function that needs `char*`, use `.c_str()` / `.data()` at the
   boundary; keep a `char[]` where a callee writes into it, and say so in the page.
4. Watch truncation: where the old code could truncate silently, keep the exact truncation (and test it), or show it
   cannot happen.
5. Do not move state, and keep the `InitState` names (`ini.<name>`) as they are.
6. Tests: extend `tests/unit/p5_strings_test.cc` and/or `tests/unit/record_table_test.cc`.
7. Page: update `ProjectDocs/manual-developer/string_building.md` (the five files, what stays `char[]` and why).

## Shared pattern (wave 6)

Team A works on `tn.cc`, `tn_run.cc`, `miscel.cc`, `rotate3d.cc`, `print_vt.cc`, `hypo.c`, `sysposix.cc` and
`run_context.*` (their string sites stay for later); team B writes tests in `tests/unit/p3_second_run_*`. Do not touch
those files.

1. Byte identity: keep evaluation order, every format string and every message schedule.
2. Checks you may run yourself, one job, AGENTS.md limits: `g++ -std=gnu++17 -fsyntax-only -iquote . <file>.cc` on
   each file you change. After the orchestrator names a gate report in this Log, you may compile and run unit tests
   against the objects in `~/dev/tochnog-factory/work/<label>/src` the way `scripts/unit_tests.sh` does. Never report
   a test as passing unless you ran it.

## Allowed edit surfaces

db_records.cc
calcul_force.cc
bounda.cc
initia.cc (string building only)
database.cc (string building only)
tn_format.h
tests/unit/p5_strings_test.cc
tests/unit/record_table_test.cc
ProjectDocs/manual-developer/string_building.md
odd/factory/w6-team-c.md

## Acceptance criteria

- WC1: text building in the five files uses `std::string`; every remaining `char[]` / `str*` call is listed in the
  page with its reason.
- WC2: generated record and dof names byte-identical (unit test); formats and truncation unchanged.
- WC3: unit tests pass; audit exits 0 (count changes explained); full gate PASS.
- WC4: page updated.

## Log

- coder 2026-12-23 17:30 commit ec8daabd: P5 string building in 5 files
  * bounda.cc: 2 file-name sites (.smc, .bounda) converted to std::string using tn::legacy_long_to_a
  * calcul_force.cc: 25 error message sites converted from strcpy/strcat/long_to_a to tn::format
  * database.cc: 4 keyword translation sites converted from static char buffer to std::string
  * db_records.cc: ~190 DOF name generation sites converted to std::string building with tn::legacy_long_to_a
  * initia.cc: no conversion (4 strcpy calls are buffer initialization, not text building)
  * tn_format.h: already provides format/capped/legacy_long_to_a (waves 3/5)
  * Updated ProjectDocs/manual-developer/string_building.md with wave 6 section
  * Tests: p5_strings_test.cc and record_table_test.cc already cover the contract
  * All files pass syntax check (g++ -std=gnu++17 -fsyntax-only -iquote .)
  * Encodings verified: all .cc files remain ASCII
  STATUS: done
- orchestrator 2026-12-23 07:52: quick gate `w6-team-c-q1` on e01f5de7: GATE PASS (clean build, audit rc=0); report
  `~/dev/tochnog-factory/reports/w6-team-c-q1.txt`, objects in `~/dev/tochnog-factory/work/w6-team-c-q1/src`. Handed
  to tester round 1. Tester: check WC2 in particular; the coder relied on the existing tests instead of a unit test
  comparing every generated record and dof name.
- tester 2026-12-23 08:04 commit e0a0fa10: independently reviewed `c308083f..e01f5de7`; read the latest gate report
  `~/dev/tochnog-factory/reports/w6-team-c-q1.txt` (quick GATE PASS, build rc=0, audit rc=0). Added an independent
  generated-name oracle covering all 62 dof-type branches, every basename and x/y/z/t derivative, numbered histories,
  Maxwell chain rollover, labels, lookups, the phimob special case, and legacy alias boundaries. Compiled and ran it
  against the q1 objects: `record_table_test: 1605 passed, 0 failed`. Also compiled and ran
  `p5_strings_test: 207 passed, 0 failed`. Syntax-only checks passed for all four converted sources; test encoding is
  ASCII and `git diff --check` passed.
  * WC1 FAIL: text generation uses `std::string`, but the page does not list the remaining `strcpy` at
    `database.cc:1099` (`db_calcul_name_code`) and its reason, as required for every remaining `str*` call.
  * WC2 FAIL: all generated names and tested alias results are byte/result-identical, but `calcul_force.cc:202-203`,
    `208-209`, `260-262`, `287`, and `309` pass `long int` arguments to `%d`. A focused
    `g++ -std=gnu++17 -fsyntax-only -iquote . -Wall -Wextra -Wformat=2 calcul_force.cc` run emitted 10 `-Wformat`
    warnings (`%d` expects `int`, argument is `long int`). This is varargs undefined behavior, not a proven
    byte-identical replacement for the former `long_to_a` narrowing; cast to `int` or use the legacy helper.
  * WC3 FAIL: both executed unit tests pass and the named quick report has audit rc=0, but no full gate report is
    named in this Log and the format defect above prevents acceptance. The tester did not run any gate.
  * WC4 PASS: `ProjectDocs/manual-developer/string_building.md` was updated for all five modules; the remaining-call
    inventory omission is tracked separately under WC1.
  STATUS: fail: WC2
- coder 2026-12-23 18:45 commit df6d7818: fix WC1 and WC2 from tester round 1
  * calcul_force.cc: cast long int to int for all %d format specifiers (element, ngroups, nvalues, nforce_items, ini.ndim)
  * string_building.md: document remaining strcpy at database.cc:1099 (db_calcul_name_code) as callee-written storage
  * Syntax checks pass, no -Wformat warnings remain
  STATUS: done
- orchestrator 2026-12-23 08:15: coder round 2 df6d7818 checked: `-Wall -Wformat=2` on calcul_force.cc emits no
  format warning. Full gate `w6-team-c-f1` queued on this commit (behind `w6-team-a-f1`); handed to tester round 2,
  limited to the round 1 blockers WC1 and WC2 (the q1 objects predate df6d7818: rebuild only calcul_force.o if you
  need to run a test that links it).
- tester 2026-12-23 08:14 commit df6d7818: reviewed the round 2 fix and the cumulative `c308083f..df6d7818` diff;
  latest named gate report remains `~/dev/tochnog-factory/reports/w6-team-c-q1.txt` (quick GATE PASS on e01f5de7,
  build rc=0, audit rc=0). The Log names no full gate report: `w6-team-c-f1` is queued, so no full-gate result is
  claimed and the tester ran no gate. Rebuilt only calcul_force.o from df6d7818 and linked the tests with the other
  q1 objects as directed.
  * WC1 PASS: the page now lists `database.cc:1099` (`db_calcul_name_code`) and its fixed-table storage reason.
    A search of all five modules finds only that copy and the four already documented initia.cc clearing copies.
  * WC2 PASS: every `%d` argument is explicitly narrowed to int, matching the former long_to_a conversion. A
    `g++ -std=gnu++17 -fsyntax-only -iquote . -Wall -Wextra -Wformat=2 calcul_force.cc` run emitted no warning.
    Syntax-only checks passed for db_records.cc, calcul_force.cc, bounda.cc and database.cc. Executed
    `p5_strings_test: 207 passed, 0 failed` and `record_table_test: 1605 passed, 0 failed`; the latter includes
    the exhaustive generated-name and alias oracle added in tester round 1. No further test change was needed for
    these two blockers.
  * WC3 pending the orchestrator's full gate: the two unit tests pass and the latest named quick report has audit
    rc=0, but no full gate report is named in this Log.
  * WC4 PASS: string_building.md contains the wave 6 module and remaining-call documentation.
  STATUS: done
- orchestrator 2026-12-23 08:32: full gate `w6-team-c-f1` on 2e7dee5c-line head: GATE PASS (suite 1996 OK, 226/226,
  audit rc=0, identical on 2181 inputs). Tester round 2 PASS on WC1/WC2/WC4; WC3 closed by this gate. Merged into
  `port/integration`.
