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
