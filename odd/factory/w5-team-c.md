# Wave 5, team C: P5 strings in `calcul.cc` and `input.cc`

Branch `port/w5-team-c`, based on `port/integration`. Rules: `odd/factory/RULES.md`. Spec:
`odd/tasks/cpp-port-factory.md` T7g (S4, S7). Background: `ProjectDocs/manual-developer/string_building.md` and
`tn_format.h` (wave 3 team D did the same in `print*.cc`), `input_state.md` (wave 4 moved the parser state).

Hard constraint: outputs stay byte-identical to the frozen C oracle on 2181 inputs (full gate), the CLI keeps its
stdout, stderr and exit status, `scripts/audit_db_buffers.py` exits 0. Tests never read Git history or a fixed
commit. Work in bounded chunks, commit after each, report progress in the Log.

## Unit

Milestone P5 (`ProjectDocs/MILESTONES_MIO.md` Part 2): "`char[]` buffers become `std::string` where text is built;
printf-style number formatting is kept." Scope: `calcul.cc` (85 `strcpy`/`strcat`/`strncpy`/`sprintf` sites) and
`input.cc` (37).

1. Replace `strcpy` / `strcat` / `strncpy` / `sprintf` used to BUILD text (names, labels, messages, file names) with
   `std::string` building. Reuse the helpers in `tn_format.h`; add one there only if none fits (header-only, with
   unit tests). Where a number is formatted, keep the exact printf-style format. Never change the bytes written or the
   text compared.
2. Where a buffer is passed to a C API or a legacy function that needs `char*`, use `.c_str()` / `.data()` at the
   boundary; keep a `char[]` where a callee writes into it, or where it is a parser token buffer of `InputState`
   (its size is part of the parser's limits and messages), and say so in the page.
3. Watch truncation: `strncpy` into `char[MCHAR]` truncates silently; a `std::string` does not. Where the old code
   could truncate, keep the exact truncation (and test it), or show it cannot happen.
4. Do not move state: the parser state is in `tn::InputState` (wave 4) and the `initia.cc` globals (`ndim`,
   `nuknwn`, `data_file`, ...) are renamed by team A's codemod, rerun after your merge. Use those names as they are now.
5. Tests: extend `tests/unit/p5_strings_test.cc` for any new helper; add focused cases for the truncation points of
   item 3.
6. Page: update `ProjectDocs/manual-developer/string_building.md` (the two files, what stays `char[]` and why); README
   index unchanged unless you add a page.

## Shared pattern (wave 5)

Team A (P3.3b codemod over every consumer of the `initia.cc` globals) and team B (P3.5 worker scratch in `sysposix.cc`,
`polynom.cc`, `plasti_i.cc`, ...) work in parallel. Do not touch `initia.cc`, `tochnog.h` declarations or
`thread_local` scratch.

1. Byte identity: keep evaluation order, every format string and every message schedule.
2. Checks you may run yourself, one job, AGENTS.md limits: `g++ -std=gnu++17 -fsyntax-only -iquote . <file>.cc` on
   each file you change. After the orchestrator names a gate report in this Log, you may compile and run unit tests
   against the objects in `~/dev/tochnog-factory/work/<label>/src` the way `scripts/unit_tests.sh` does. Never report
   a test as passing unless you ran it.

## Allowed edit surfaces

calcul.cc
input.cc
tn_format.h
tests/unit/p5_strings_test.cc
ProjectDocs/manual-developer/string_building.md
odd/factory/w5-team-c.md

## Acceptance criteria

- WC1: text building in `calcul.cc` and `input.cc` uses `std::string`; every remaining `char[]` / `str*` call is
  listed in the page with its reason.
- WC2: formats and truncation unchanged (tests for each truncation point).
- WC3: unit tests pass; audit exits 0 (count changes explained); full gate PASS.
- WC4: page updated.

## Log

- coder 2026-12-22 22:25 commit 6a6c2646: P5 std::string pass over `calcul.cc` (85 `strcpy`/`strcat` sites -> std::string post_calcul item labels: `unknown_name`, `outname`, `outname_without_extension`, `str`, `safety_stem`, `force_stem`, `force_comp`) and `input.cc` (37 sites: the reader file names `data_file_base+".run"`, `tn::legacy_long_to_a(icontrol)+".dat"`, gmsh/abaqus/feflow literals, and the abaqus/feflow element type names `str2` become std::string; parser token buffers `str`, `str_tmp`, `str_total`, `tmp_str`, `saved_first_value`, `define_words`, `arithmetic_words`, `initialization_names`, `line`, `eltype` stay `char[]`). `calcul_add_item` now takes `const std::string&`; every `long_to_a` index -> `tn::legacy_long_to_a`. Added `test_calcul_item_names` / `test_input_filename` to `tests/unit/p5_strings_test.cc`; updated `ProjectDocs/manual-developer/string_building.md` (both files, what stays `char[]` and why). Evidence: `g++ -std=gnu++17 -fsyntax-only -iquote .` exit 0 on `calcul.cc`, `input.cc` and the test file; `file` shows ASCII sources / UTF-8 doc (no re-encoding). No gate report is named in this Log yet, so I did not run unit tests or a build (the orchestrator runs the gates).
  STATUS: done

- orchestrator 2026-12-22: quick gate `w5-team-c-q1` PASS on ef18d1d4 (clean build; audit rc 0, counts unchanged:
  array_* 1639, db 2478, ok 3507, REVIEW 20, skip 662, unresolved 274). Report:
  ~/dev/tochnog-factory/reports/w5-team-c-q1.txt. Quick skips suite and unit tests; the full gate runs them. Tester
  round 1: review WC1-WC4 on `port/integration..HEAD`, with particular care for byte identity of every changed
  format and every truncation point (item 3); you may compile and run `p5_strings_test` against the gate objects in
  ~/dev/tochnog-factory/work/w5-team-c-q1/src as scripts/unit_tests.sh does (one job, AGENTS.md limits, scratch under
  ~/dev/tochnog-factory/scratch/w5-team-c).
  STATUS: handed to tester

- tester 2026-12-22 22:35 commit (this entry): round 1 reviewed `port/integration..HEAD` and every production hunk in
  `6a6c2646^..6a6c2646`; the coder stayed inside the allowed surfaces. Latest gate report named in this Log:
  `~/dev/tochnog-factory/reports/w5-team-c-q1.txt`, quick GATE PASS at `ef18d1d4` (clean build rc 0, audit rc 0;
  suite and unit tests skipped). Audit counts are unchanged: array_* 1639, db 2478, geometry 60, get_group_data 161,
  msf_element_rule 5; REVIEW 20, ok 3507, skip 662, unresolved 274. Independent `g++ -fsyntax-only` checks passed on
  `calcul.cc`, `input.cc` and `tests/unit/p5_strings_test.cc`; `git diff --check` passed and `file` confirms ASCII
  sources/tests and UTF-8 documentation. Added complete PRIVEC, TOTAL, PRIVAL/GLOBAL safety and 2D/3D FORCE sequence
  pins, largest-defined-input runtime filename boundary checks, and a live `db_number` comparison of
  `str2.c_str()+1` against the former `&str2[1]` for all six converted element names. Corrected the page's stale audit
  counts to the named quick report. Built the test against `~/dev/tochnog-factory/work/w5-team-c-q1/src` objects in the
  permitted scratch directory and ran it with the required limits: 207/207 checks passed, 0 failed.
  Verdicts — WC1 PASS (all converted text building uses `std::string`; every remaining parser/callee-written buffer
  and `str*` call is covered by the page's reasons); WC2 PASS (legacy integer formatting and every generated suffix
  stay byte-identical, no converted statement adds truncation, defined-limit filenames are pinned, 207/207); WC3
  PENDING only for the full gate: focused unit tests and quick audit PASS, but no full gate report is named in this
  Log, so the complete suite and 2181-input byte comparison remain for the orchestrator; WC4 PASS (the developer page
  now describes both modules, all retained buffers, tester coverage and the actual quick-audit counts).
  Risk: none (this tester diff changes only tests and documentation; production byte identity still requires WC3's full gate).
  STATUS: done

- orchestrator 2026-12-22: full gate `w5-team-c-f1` PASS on 5b19d445 (suite and unit tests pass; output identical on
  2181 inputs). Report: ~/dev/tochnog-factory/reports/w5-team-c-f1.txt. Merged into `port/integration`.
  STATUS: merged
