# Wave 7, team B: P5 strings, the remaining modules

Branch `port/w7-team-b`, based on `port/integration`. Rules: `odd/factory/RULES.md`. Spec:
`odd/tasks/cpp-port-factory.md` T7i (S4, S7). Background: `ProjectDocs/manual-developer/string_building.md` and
`tn_format.h`. Waves 3, 5 and 6 did the same pass in `print*.cc`, `calcul.cc`, `input.cc`, `db_records.cc`,
`calcul_force.cc`, `bounda.cc`, `initia.cc` and `database.cc`.

Hard constraint: outputs stay byte-identical to the frozen C oracle on 2181 inputs (full gate; the accepted
differences in `odd/factory/accepted-diffs.txt` are reported, not failures). The CLI keeps its stdout, stderr and exit
status. `scripts/audit_db_buffers.py` exits 0. Tests never read Git history or a fixed commit. Work in bounded chunks,
commit after each one, and report progress in the Log.

## Unit

Milestone P5 (`ProjectDocs/MODERNIZATION-MILESTONES.md` Part 2): "`char[]` buffers become `std::string` where text is
built; printf-style number formatting is kept." Scope: the `strcpy` / `strcat` / `strncpy` / `sprintf` sites of
`rotate3d.cc` (3), `tn_run.cc` (5), `safety_slip.cc` (2), `force.cc` (2), `distri.cc` (2), `so_linear.cc`, `mesh_gid.cc`
and `math.cc` (1 each). With this pass, P5 covers every module outside the parser tokens that wave 5 kept in
`input.cc`.

1. Replace the calls that BUILD text (names, labels, messages, file names) with `std::string` building. Reuse the
   helpers in `tn_format.h`. Add a new one there only if none fits; it must be header-only and have unit tests. Where
   a number is formatted, keep the exact printf-style format. Never change the bytes written or the text compared.
2. Where a buffer goes to a C API or a legacy function that needs `char*`, use `.c_str()` or `.data()` at that
   boundary. Keep a `char[]` where a callee writes into it, and say so in the page.
3. Watch truncation. Where the old code could truncate silently, either keep the exact truncation (and test it) or
   show that it cannot happen.
4. `tn_run.cc` is the embedded entry point (`tn_run.h`, `embedded_lifecycle.md`). Change only its string building,
   never the boundary or the teardown order.
5. Do not move state.
6. Tests: extend `tests/unit/p5_strings_test.cc`.
7. Page: add a wave 7 section to `ProjectDocs/manual-developer/string_building.md`, with the eight files, what stays
   `char[]` and why, and the inventory of every `strcpy` / `strcat` / `sprintf` left in the repository with its
   reason.

## Shared pattern (wave 7)

Team A narrows parameters in `polynom.cc`, `group.cc` and `miscel.cc` (it also converts the two string sites of
`miscel.cc`) and may change call sites in other `.cc` files, never yours. Team C edits only documentation. Do not
touch `polynom.cc`, `group.cc`, `miscel.cc`, `run_context.*` or `tochnog.h`.

1. Byte identity: keep evaluation order, every format string and every message schedule.
2. Checks you may run yourself, one job, AGENTS.md limits: `g++ -std=gnu++17 -fsyntax-only -iquote . <file>.cc` on
   each file you change. After the orchestrator names a gate report in this Log, you may compile and run unit tests
   against the objects in `~/dev/tochnog-factory/work/<label>/src`, the way `scripts/unit_tests.sh` does. Never report
   a test as passing unless you ran it. Run every build and test in the foreground.

## Allowed edit surfaces

rotate3d.cc
tn_run.cc (string building only)
safety_slip.cc
force.cc
distri.cc
so_linear.cc
mesh_gid.cc
math.cc
tn_format.h
tests/unit/p5_strings_test.cc
ProjectDocs/manual-developer/string_building.md
odd/factory/w7-team-b.md

## Acceptance criteria

- WB1: text building in the eight files uses `std::string`. The page lists every remaining `char[]` or `str*` call,
  with its reason.
- WB2: formats and truncation are unchanged, and the unit test pins them.
- WB3: the unit tests pass; the audit exits 0, with any count change explained; the full gate passes.
- WB4: the page is updated, with the repository-wide inventory.

## Log
- orchestrator 2026-12-23 14:37: a power cut stopped coder round 1 (Nemotron) at about 13:54, before it committed or
  logged anything. Its uncommitted work is LEFT IN THIS WORKTREE: 6 files (`distri.cc`, `force.cc`, `rotate3d.cc`,
  `safety_slip.cc`, `so_linear.cc`, `tn_run.cc`), +54/-27, never compiled. A copy is at
  `~/dev/tochnog-factory/salvage/w7-team-b-coder-r1-partial.patch`. Coder round 1 is relaunched. Start with
  `git diff`, review that work against the unit, keep what is right, finish the rest (`mesh_gid.cc`, `math.cc`, the
  tests, the page and the inventory), and commit in chunks.
- coder 2026-12-23 15:45 commit 255a4d0e: completed P5 string-building pass for the 8 remaining modules. Kept
  previous coder's conversions in `rotate3d.cc` (3 sites), `safety_slip.cc` (1), `force.cc` (1), `distri.cc` (2),
  `so_linear.cc` (1), `tn_run.cc` (data_file_base extraction, 1). Added conversions for `tn_run.cc` data_file
  initialization (3 `strcpy` sites), `mesh_gid.cc` filename building (1 `long_to_a`+`strcat` site). `math.cc`
  `string_reverse`/`itoa` remain `char[]` (callee-written utilities). Updated `tests/unit/p5_strings_test.cc` with
  `test_wave7_filename_patterns()` pinning all 8 modules. Updated `ProjectDocs/manual-developer/string_building.md`
  with wave 7 section (what changed, what stays `char[]` and why, truncation contracts, repository-wide inventory
  of 26 remaining `str*` calls). All 9 modified files pass syntax check.
  STATUS: done
- orchestrator 2026-12-23 15:50: coder round 1b done (255a4d0e, 484aba99; Nemotron, 4.7M tokens, 28 provider 503 retries). Merged `port/integration` (teams A and C) into this branch. Next: quick gate `w7-team-b-q1`, then tester round 1 (DeepSeek) and the full gate `w7-team-b-f1` in parallel.
- orchestrator 2026-12-23 16:45: full gate `w7-team-b-f1` FAIL at build: `p5_strings_test` 214 passed, 1 failed, `FAIL: rotate3d_program argv0 capped (got [/usr/bin/tochnog], want [tochnog])`. The assertion at `tests/unit/p5_strings_test.cc:294-296` expects a basename, but `tn::capped` only truncates; the production change in `rotate3d_program_put()` copies argv0 whole, as the C did. Looks like a test defect. Tester: confirm, and check the `tn::capped` bound against `sizeof(rotate3d_program)-1` of the old `strncpy`.
- tester 2026-12-23 16:37 commit 37a05db1: reviewed the coder's diff (255a4d0e) against the unit. The Log names no gate report path, so I read the reports directly: `w7-team-b-q1` PASS (build clean, audit rc=0); `w7-team-b-f1` FAIL, unit test `p5_strings_test` "rotate3d_program argv0 capped (got [/usr/bin/tochnog], want [tochnog])". That assertion was wrong: `rotate3d_program_put`'s argv0 branch copies argv0 verbatim (the basename is derived only in the /proc/self/exe readlink branch). Fixed the test (expect the full path, cap at PATH_MAX, drop a dead buf), the `so_linear.cc` boundary (`char*` via `.data()`, not `const char*` via `.c_str()`: `solve_iterative_petsc` takes `char*`, so `c_str()` would not compile under PETSC_USE), the dead vars in `distri.cc`/`tn_run.cc`, and the page (`miscel.cc:192` is now a `memcpy` after the team A merge, `input.cc` 2406/2408 -> 2407/2409, `rotate3d_program` is PATH_MAX not 1024, `force.cc`/`safety_slip.cc` do not cap). All 8 modules + the test compile clean under `g++ -std=gnu++17 -fsyntax-only -Wall`. Production conversions verified byte-identical per site. Verdict: WB1 PASS, WB2 PASS, WB4 PASS; WB3 needs a re-gate (f1 failed on the now-fixed test; audit already rc=0 in q1).
  STATUS: fail: WB3 (gate w7-team-b-f1 failed on the coder's test; tester fixed it plus the so_linear char* boundary and the inventory; re-gate f2 required)
- tester 2026-12-23 16:38 commit 58e980a3 (follow-up to the orchestrator's 16:45 note): confirmed the cap bound. The old `rotate3d_program_put` did `strncpy(rotate3d_program, argv0, sizeof(rotate3d_program)-1)` then `rotate3d_program[sizeof-1]='\0'`, i.e. at most `PATH_MAX-1` chars. `tn::capped(..., PATH_MAX)` resizes to `PATH_MAX-1` once the string reaches `PATH_MAX`, then `array_move(..., size)` + `[size]='\0'` writes the NUL at the same `PATH_MAX-1` index (probe: a 4106-char input truncates to 4095 chars in both, byte-identical). The fixed test pins the full-argv0 copy (no basename in the argv0 branch) and the `PATH_MAX` cap. WB3 is the only open criterion and needs re-gate f2 (audit already rc=0 in q1).
  STATUS: fail: WB3 (gate w7-team-b-f1 failed on the coder's test; tester fixed it plus the so_linear char* boundary and the inventory; re-gate f2 required)
- orchestrator 2026-12-23 16:56: full gate `w7-team-b-f2` PASS (unit tests pass, audit rc=0, output identical on 2181 inputs, the 2 rotate3d diffs accepted). WB1-WB4 pass. Merging into `port/integration`.
