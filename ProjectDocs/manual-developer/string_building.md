# String building in the print modules (P5)

Status: wave 3 team D (`port/w3-team-d`), milestone M15/P5 of
`ProjectDocs/MILESTONES_MIO.md` Part 2. Scope: the output writers `print*.cc`
only. Wave 4 does `calcul.cc`, `input.cc` and the rest.

## What changed and why

The print modules built file names, labels and headers in fixed `char[MCHAR]`
buffers with `strcpy` / `strcat` / `strncpy` / `sprintf` (and, after wave 2,
`snprintf`). P5 replaces that text building with `std::string` concatenation.
Number formatting stays printf-style: the port is a refactoring, and every
formatted byte must stay identical to the frozen C line. C++ stream formatting
of numbers is not used anywhere in this change.

The print state (sequence counters, smoothing windows, GiD options, the FRD
`-yes` file state) is deliberately untouched: it belongs to plan stage P3.7
(`p3_database_plan.md`).

## The helper: `tn_format.h` (header-only)

- `tn::format(fmt, ...)` — formats with `vsnprintf` into a `std::string`.
  The result is byte-identical to `snprintf` into a large enough buffer:
  same digits, widths, zero padding, signs, `%g` / `%e` doubles. A GCC
  `format(printf, 1, 2)` attribute makes the compiler check the arguments
  against the format string at every call site.
- `tn::capped(s, cap)` — truncates to `cap-1` characters, reproducing the
  observable truncation of a replaced `snprintf(buf, cap, ...)`. Used where
  the old call formatted into a fixed `char[cap]` (file names at `MCHAR`).
- `tn::legacy_long_to_a(n)` — the exact `std::string` replacement of
  `long_to_a(n, buf)` (`miscel.cc`). **Gotcha:** `long_to_a` narrows its
  `long` argument to `int` before printing digits, so the replacement is
  `tn::format("%d", (int)n)`, *not* `"%ld"` of `n`. Identical for every value
  where the original has defined behavior (the narrowed `int` is not
  `INT_MIN`, whose negation overflows in the original). Callers pass record
  indices and counters, far inside that range.

Rules for formats:

1. Keep the exact printf format string of the replaced call (`_%03ld`,
   `%c%ld`, `%s_%ld`, ...). Never switch a number to `std::to_string` or a
   stream unless it is provably byte-identical; in this unit none was.
2. A replaced `strcpy`/`strcat` chain becomes `std::string` concatenation
   (`a + b + ".dbs"`); the old chain had no truncation contract (it overflowed
   the fixed buffer, undefined behavior, for names longer than `MCHAR-1`).
   `std::string` removes that hazard and is identical for every defined case.
3. A replaced `snprintf(buf, cap, ...)` keeps its truncation through
   `tn::capped(..., cap)`.
4. A replaced `strncpy(dst, src, n); dst[n] = '\0'` prefix copy becomes
   `std::string(src).substr(0, n)` (same bytes, also for short sources).

## Boundaries: where `char[]` stays

- **C APIs and streams that take `const char*`** (`fopen`, `ofstream::open`,
  `pri`, `system`, ...): pass `.c_str()` of the built `std::string`.
- **Print state globals stay `char[]`** (P3.7 owns them): the FRD `-yes`
  file name (`frd_yes_filename`, `print_fr.cc`), the OpenDX field-name table
  (`field_names`, `print_dx.cc`), the per-file base names of `print_node.cc`
  (`base`), and similar state listed in `p3_database_plan.md` section 2.4.
  A built `std::string` is copied into such a buffer at the boundary with
  `strcpy` (or `strncpy` where the old code truncated); these are the only
  remaining copy calls, listed below.
- **Buffers a callee writes into** stay `char[]`: `long_to_a(n, str)` in
  modules outside this unit, and any scratch passed by pointer to a routine
  that fills it. Inside `print*.cc` the `long_to_a` scratch is replaced by
  `tn::legacy_long_to_a`, which needs no buffer.

## Remaining copy calls (justified)

Complete list after the conversion (verified by
`grep -nE 'strcpy|strcat|strncpy|sprintf' print*.cc`). Every remaining call
writes into a print-state buffer owned by plan stage P3.7
(`p3_database_plan.md` section 2.4); none builds text in a local scratch
buffer. No `strcat`, `strncpy` or `sprintf` remains in any `print*.cc`.

- `print_fr.cc:276` — `strcpy(frd_yes_filename, filename.c_str())`.
  `frd_yes_filename` is the run's FRD `-yes` file-name state (P3.7); the
  boundary copies the built name into the state buffer exactly as before.
- `print_dx.cc:159,185,197,223` — `strcpy(field_names[nfield],
  dof_type_name.c_str()/outname.c_str())`. The OpenDX field-name table is
  run-context call scratch owned by P3.7; it stays `char[][]` and receives
  the built names at the boundary.
- `print_node.cc:197,213,229` — `strcpy(base[nfiles], ...)`. `base` is the
  per-part file-base name table of the node print (P3.7 state, with
  `vind`); the sources are already C strings (`db_name`,
  `post_calcul_name`), so these are plain state writes, not text building.
- `print_node.cc:184,241` — `snprintf(base[nfiles], MCHAR, "%s_%ld", ...)`.
  `snprintf` is not on the forbidden list; these write directly into the
  P3.7 state buffer with its exact `MCHAR` truncation and stay unchanged.

C boundaries kept as `const char*` parameters (callers pass `.c_str()`):
`print_history_line` (`print_hi.cc`), `gmsh_block_begin` / `gmsh_block_end`
(`print_gm.cc`, fprintf), `fopen`, `ofstream::open`, `pri`,
`SqliteDB::exec`. `string_shorten` (math.cc) is no longer called from any
`print*.cc`; `tn::shorten` replaces it with the same truncation contract.

## Verification

- `tests/unit/p5_strings_test.cc` (run by `scripts/unit_tests.sh` after each
  build): `tn::format` against `snprintf` for integer widths, padding, signs,
  `%g`/`%e`/`%.12g`/`%.6f` doubles, negative and large values, empty and
  over-`MCHAR` results; `tn::legacy_long_to_a` against the real `long_to_a`
  including values whose `int` narrowing changes the digits; `tn::capped`
  against `snprintf` truncation at the capacity boundary; the file-name
  chains the modules used to build.
- The factory quick/full gates compare suite and corpus output byte-for-byte
  with the frozen C oracle (2181 inputs); the full gate follows the tester.
- `scripts/audit_db_buffers.py` exits 0 after the conversion, with counts
  identical to the wave-2 integration baseline (`integration-w2`): scanned
  array_* 1636, db 2478, geometry 60, get_group_data 161, msf_element_rule 5;
  verdicts REVIEW 20, ok 3501, skip 662, unresolved 277. This unit changes no
  database-read buffer, so the counts are unchanged.
- Encodings verified with `file` before/after: `print_g6.cc` stays
  ISO-8859 (byte-level edits only), every other `print*.cc` stays ASCII.

## Differences with the Professional version

None introduced: this is an internal refactoring of the GNU port; all output
bytes, messages and exit statuses are unchanged.

## Pending

- Wave 4 / P3.7: move the print state (counters, windows, options and the
  `char[]` state buffers listed above) into the run context; the boundary
  copies then disappear.
- Wave 4: the same string-building pass over `calcul.cc`, `input.cc` and the
  remaining modules.