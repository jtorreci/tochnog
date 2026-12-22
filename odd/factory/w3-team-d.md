# Wave 3, team D: P5 strings in the print modules

Branch `port/w3-team-d`, based on `port/integration`. Rules: `odd/factory/RULES.md`. Spec:
`odd/tasks/cpp-port-factory.md` T7e (S4, S7); plan: `ProjectDocs/manual-developer/p3_database_plan.md` (read sections 1, 3, 4, 6 and the row of your stage).
Line numbers in the plan were taken before wave 2 moved the record table out of `database.cc` (now
`db_records.cc`); locate code by name, not by line.

Hard constraint for every stage: outputs stay byte-identical to the frozen C oracle on 2181 inputs (full gate),
the CLI keeps its stdout, stderr and exit status, `scripts/audit_db_buffers.py` exits 0. Tests never read Git
history or a fixed commit. Work in bounded chunks, commit after each, report progress in the Log.

## Unit

Milestone P5 (`ProjectDocs/MILESTONES_MIO.md` Part 2): "`char[]` buffers become `std::string` where text is built;
printf-style number formatting is kept." Scope: the output writers `print*.cc` only (wave 4 does `calcul.cc`,
`input.cc` and the rest, which later P3 stages also move).

1. In `print*.cc`, replace `strcpy` / `strcat` / `strncpy` / `sprintf` used to BUILD text (file names, labels,
   headers) with `std::string` building. Where a number is formatted, keep the exact printf-style format (for
   example a small helper that formats with `snprintf` into a `std::string`, or `std::to_string` ONLY when it is
   provably identical). Never change the bytes written.
2. Where a buffer is passed to a C API that needs `char*`, use `.c_str()` / `.data()` at the boundary; keep a
   `char[]` where a callee writes into it, and say so in the page.
3. Do not touch the print state (counters, windows, options): that is plan stage P3.7.
4. Unit tests `tests/unit/p5_strings_test.cc` for any new helper (exact formats, edge widths, negative and large
   numbers).
5. Run the buffer audit (it must stay at exit 0; if a removed buffer changes its counts, report the new counts and why).
6. Developer page `ProjectDocs/manual-developer/string_building.md` (the helper, the rule for formats, what stays
   `char[]` and why) plus the README index entry.

## Allowed edit surfaces

print*.cc
tn_format.h (new helper header, if needed; header-only)
tests/unit/p5_strings_test.cc
ProjectDocs/manual-developer/string_building.md
ProjectDocs/manual-developer/README.md
odd/factory/w3-team-d.md

## Acceptance criteria

- WD1: no `strcpy`/`strcat`/`strncpy`/`sprintf` builds text in `print*.cc` (remaining calls listed and justified
  in the page).
- WD2: formats unchanged; helper unit-tested.
- WD3: audit exit 0 (counts reported).
- WD4: full gate PASS.
- WD5: developer page and README index present.

## Log

- coder 2026-12-22 16:01 commit 58663ed3: round 1 progress. Delivery strategy for this unit: bounded
  per-module chunks, one commit each, slice boundaries recorded here (the ~34k-line slice counter spans the
  whole integrated factory history since origin/master, not this unit). Done: (1) `2d1c1b3e` helper
  `tn_format.h` (`tn::format`, `tn::capped`, `tn::legacy_long_to_a`), unit test `tests/unit/p5_strings_test.cc`,
  developer page `string_building.md` + README index; (2) `58663ed3` six simple writers (`print.cc`,
  `print_db.cc`, `print_da.cc`, `print_beam_force_moment.cc`, `print_interface_stress.cc`,
  `print_materi_stress_force.cc`): file-name chains to `std::string`, wave-2 `snprintf` names keep MCHAR
  truncation via `tn::capped`, interface-stress 3D line table to `vector<string>`. All six syntax-check clean
  (`g++ -fsyntax-only -Wall -Wformat`), no `strcpy/strcat/strncpy/sprintf` left in them, encodings unchanged
  (ASCII). Key finding: `long_to_a` (miscel.cc) narrows its long argument to int, so the exact replacement is
  `tn::format("%d", (int)n)`, pinned against the real `long_to_a` in the unit test. Remaining: 19 print modules
  in four chunks (hi/ma/un/el/pl/tb, g5/g6/gd/gi, fr/dl/dx, gm/node/te/vt), then buffer audit, final docs and
  handoff. Estimate: the remaining chunks are of similar size to chunk 2; print-state globals
  (`frd_yes_filename`, `field_names`, `base`) stay `char[]` with justified boundary copies (P3.7). No gate
  report is named in this Log yet; the orchestrator runs the quick gate after the coder.
  STATUS: done

- coder 2026-12-22 16:18 commit 5d4a5a82: round 1 complete; this docs+log commit closes the round.
  All 25 `print*.cc` surveyed; the 23 with text building converted in six bounded chunks (slice
  boundaries recorded here per the delivery strategy; the ~35k-line slice counter spans the whole
  integrated factory history since origin/master, not this unit). Commits: `2d1c1b3e` helper
  `tn_format.h` (`tn::format`, `tn::capped`, `tn::legacy_long_to_a`, later `tn::shorten`) +
  `tests/unit/p5_strings_test.cc` + `string_building.md` + README index; `58663ed3` print/db/da/
  beam_force_moment/interface_stress/materi_stress_force; `79962fc6` hi/ma/un/el/pl/tb; `25f54f4d`
  g5/g6/gd/gi; `01b21e0b` fr/dl/dx; `5d4a5a82` gm/node/te/vt. Evidence: every converted file passes
  `g++ -std=gnu++17 -fsyntax-only -Wall -Wformat` (exit 0); `grep -nE 'strcpy|strcat|strncpy|sprintf'
  print*.cc` leaves exactly 8 `strcpy`, all writes into P3.7 print-state buffers
  (`frd_yes_filename` print_fr.cc:276; `field_names` print_dx.cc:159/185/197/223; `base`
  print_node.cc:197/213/229), plus 2 `snprintf` into `base` (print_node.cc:184/241, not on the
  forbidden list) — all listed and justified in `string_building.md`. No `strcat`/`strncpy`/`sprintf`
  remains; no raw `long_to_a` call remains (all `tn::legacy_long_to_a`). Print state untouched
  (counters, windows, options, `base`/`vind`, `frd_yes_*`, `smooth_buf`, `gid_*`). Encodings verified
  with `file`: print_g6.cc stays ISO-8859 (byte-level edits, no non-ASCII line changed), all others
  ASCII. `scripts/audit_db_buffers.py` exit 0, counts identical to the `integration-w2` baseline
  (array_* 1636, db 2478, geometry 60, get_group_data 161, msf_element_rule 5; REVIEW 20, ok 3501,
  skip 662, unresolved 277) — no database-read buffer changed. Unit tests pin `tn::format` against
  `snprintf` (widths, padding, signs, %g/%e doubles, negative/large values, over-MCHAR results),
  `tn::legacy_long_to_a` against the real `long_to_a` including its int narrowing, `tn::capped`
  against snprintf truncation at the capacity boundary, and `tn::shorten` against the real
  `string_shorten`. Key findings for the tester: (1) `long_to_a` narrows long to int — the replacement
  is `"%d"` of `(int)n`, not `"%ld"`; (2) replaced `snprintf` names keep their MCHAR truncation via
  `tn::capped`, replaced strcpy/strcat chains had no truncation contract (overflow was UB); (3) the
  FRD `block` lambda and `frd_dof_name`/`dof_line_extension`/`print_history_filename` helpers changed
  signature to std::string (all file-local); (4) print_pl.cc keeps the calcul label's
  trailing-character drop and the shared `length` value. Fallback note: one `gentle-ai-worker`
  delegation for chunk 4 failed ("assistant reported an error", no edits made); per the rules it was
  not retried and the chunk was done inline. No gate report is named in this Log yet; the orchestrator
  runs the quick gate after the coder and the full gate after the tester. Tester: review
  `git diff 4744adbc..HEAD` (28 files, +768/-428), check WD1-WD5; WD4 awaits the full gate.
  STATUS: done

- orchestrator 2026-12-22 commit db93021b: quick gate `w3-team-d-q1` PASS (clean build, audit 0). Report: ~/dev/tochnog-factory/reports/w3-team-d-q1.txt. Quick skips suite and unit tests. Tester round 1: review WD1-WD5 on `port/integration..HEAD`: format equivalence of every replaced call (widths, int narrowing of long_to_a, MCHAR truncation), encodings (print_g6.cc ISO-8859); you may build `tests/unit/p5_strings_test.cc` against the gate objects in ~/dev/tochnog-factory/work/w3-team-d-q1/src (one job, AGENTS.md limits, scratch under ~/dev/tochnog-factory/scratch/w3-team-d). The full gate (byte comparison of every output file) runs after your verdict.
  STATUS: handed to tester

- tester 2026-12-22 17:05 commit (this entry): round 1 review of `4744adbc..HEAD` (28 files, +826/-428;
  merge base with `port/integration` is 4744adbc, so the review range is exactly this unit's work). Latest
  gate report named in the Log: `~/dev/tochnog-factory/reports/w3-team-d-q1.txt` (quick, commit db93021b):
  GATE PASS, clean build rc=0, audit rc=0. Independent checks:
  (a) Re-read every hunk of the six coder chunks. Format equivalence verified call by call: every replaced
  `snprintf(buf, MCHAR, fmt, ...)` keeps `fmt` verbatim under `tn::capped(tn::format(fmt, ...), MCHAR)`
  (gmsh/tecplot/vtk/node/db/gi names); every replaced `strcpy`/`strcat` chain becomes plain `std::string`
  concatenation (no truncation contract existed); `sprintf` replacements keep their format strings
  (`_%03ld`, `_%04ld`, `%c%ld`, `%c%s`, `%s_%ld`, the print_tb SQL inserts with `%ld`/`%g`). The
  `long_to_a` int narrowing claim is correct (`miscel.cc:1376` `m = (int) n`), so `tn::format("%d",(int)n)`
  is the exact replacement; no raw `long_to_a` call remains in `print*.cc`. `string_shorten` (`math.cc:966`)
  truncates only when strictly longer; `tn::shorten` matches and only adds a guard where the original is
  undefined (negative length). print_pl.cc keeps the calcul label trailing-character drop and the shared
  `length` value; print_fr.cc `frd_dof_name`/component tables produce the same bytes (substr(0,2) equals
  the old `strncpy`+`'\0'` also for short sources); print_interface_stress.cc keeps the MAX_3D_LINES bound
  check before `push_back`. No `.c_str()` of a temporary outlives its full expression; C boundaries
  (`print_history_line`, `gmsh_block_begin/end`, `fopen`, `pri`, `SqliteDB::exec`) keep `const char*`.
  (b) `grep -nE '\b(strcpy|strcat|strncpy|sprintf)\s*\(' print*.cc`: exactly the 8 `strcpy` the page lists,
  all writes into P3.7 print state (`frd_yes_filename` print_fr.cc:276; `field_names` print_dx.cc:159/185/
  197/223; `base` print_node.cc:197/213/229), plus 2 `snprintf` into `base` (print_node.cc:184/241, not on
  the forbidden list). No `strcat`/`strncpy`/`sprintf` remains. print_cm.cc and print_rs.cc contain no text
  building at all; correctly untouched. No `to_string`/`stringstream` introduced anywhere in `print*.cc`.
  (c) Encodings: `file` shows `print_g6.cc` still ISO-8859 and the diff introduces no non-ASCII byte
  (checked with a byte-level grep of the diff); all other touched sources stay ASCII.
  (d) Built `tests/unit/p5_strings_test.cc` against the quick-gate objects in
  `~/dev/tochnog-factory/work/w3-team-d-q1/src` (one job, `ulimit -v 4000000`, scratch
  `~/dev/tochnog-factory/scratch/w3-team-d`): 153/153 pass, so `tn::legacy_long_to_a` and `tn::shorten`
  match the real `long_to_a` / `string_shorten` object code. Added tester pins (this commit): the
  print_node `%s.%04ld` and print_tb SQL `%ld`/`%g` patterns against `snprintf`, the FRD `%c%ld`/`%c%s`
  component names, `tn::capped` capacity 0, and the `tn::shorten` negative-length no-op guard; rebuilt and
  rerun: 159/159 pass.
  (e) Audit: gate `audit.log` exit 0 with counts identical to the `integration-w2` baseline (array_* 1636,
  db 2478, geometry 60, get_group_data 161, msf_element_rule 5; REVIEW 20, ok 3501, skip 662, unresolved
  277); this unit changes no database-read buffer.
  Nits (not blocking): print_dx.cc:75 reintroduces trailing whitespace; `tn_format.h` and the test file end
  without a trailing newline.
  Verdicts — WD1 PASS (remaining calls exactly the justified P3.7 boundary copies); WD2 PASS (formats
  unchanged, helper unit-tested, 159/159); WD3 PASS (audit 0, frozen counts); WD5 PASS (string_building.md
  + README index entry present and accurate). WD4 PENDING: the full gate (suite, unit tests, byte comparison
  on 2181 inputs) runs after this verdict.
  STATUS: done

- orchestrator 2026-12-22 commit ab73588d: tester PASS on WD1, WD2, WD3, WD5. Full gate `w3-team-d-f1` queued on this commit.
  STATUS: queued for full gate

- orchestrator 2026-12-22: full gate `w3-team-d-f1` PASS (suite, unit tests, audit 0, byte-identical on 2181 inputs). Merging into port/integration.
  STATUS: done
