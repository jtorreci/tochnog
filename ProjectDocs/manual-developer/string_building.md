# String building (P5)

Status: wave 3 team D (`port/w3-team-d`), the wave 4 P3.7 closeout, and
wave 5 team C (`port/w5-team-c`), and wave 6 team C (`port/w6-team-c`), milestone M15/P5 of
`ProjectDocs/MODERNIZATION-MILESTONES.md` Part 2. Scope: the output writers `print*.cc` (wave 3/4), the text built in `calcul.cc` and `input.cc` (wave 5), and the text built in `db_records.cc`, `calcul_force.cc`, `bounda.cc`, `initia.cc`, and `database.cc` (wave 6).

## What changed and why

The print modules built file names, labels and headers in fixed `char[MCHAR]`
buffers with `strcpy` / `strcat` / `strncpy` / `sprintf` (and, after wave 2,
`snprintf`). P5 replaces that text building with `std::string` concatenation.
Number formatting stays printf-style: the port is a refactoring, and every
formatted byte must stay identical to the frozen C line. C++ stream formatting
of numbers is not used anywhere in this change.

Wave 3 deliberately left print state (sequence counters, smoothing windows,
GiD options and the FRD `-yes` file state) to plan stage P3.7. Wave 4 moves
that state into `tn::PrintState` and replaces its remaining C string buffers
as described below (`print_state.md`).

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
- **Print-state names are `std::string` after P3.7**: the FRD `-yes` file
  name moved into `tn::PrintState`; the OpenDX field names and node base
  names became automatic string vectors because no value survives their
  call. Their eight former `strcpy` operations are direct string
  assignments, and C APIs receive `.c_str()`.
- **Buffers a callee writes into** stay `char[]`: `long_to_a(n, str)` in
  modules outside this unit, and any scratch passed by pointer to a routine
  that fills it. Inside `print*.cc` the `long_to_a` scratch is replaced by
  `tn::legacy_long_to_a`, which needs no buffer.

## Copy-call closeout (P3.7)

The complete wave 3 remainder is resolved. `frd_yes_filename` is a
`std::string` member; DX `field_names` and node `base`/`vind` are automatic
vectors whose entries are rewritten before every read in the same call. The
four DX and three node `strcpy` calls became string assignments, as did the
FRD state write. The two node `snprintf` writes became
`tn::capped(tn::format(...), MCHAR)` to keep their exact truncation.

A search for `strcpy|strcat|strncpy|sprintf` in `print*.cc` now has no
matches. No replacement changes numeric formatting or any defined file-name
bytes.

C boundaries kept as `const char*` parameters (callers pass `.c_str()`):
`print_history_line` (`print_hi.cc`), `gmsh_block_begin` / `gmsh_block_end`
(`print_gm.cc`, fprintf), `fopen`, `ofstream::open`, `pri`,
`SqliteDB::exec`. `string_shorten` (math.cc) is no longer called from any
`print*.cc`; `tn::shorten` replaces it with the same truncation contract.

## calcul.cc and input.cc (wave 5 team C)

`calcul.cc` (`calculate()`) built the post_calcul item labels in fixed
`char[MCHAR]` buffers (`unknown_name`, `outname`, `outname_without_extension`,
`str`, `safety_stem`, `force_stem`, `force_comp`) with `strcpy`/`strcat`. All
of them become `std::string`: the labels are built by concatenation
(`"abs_" + unknown_name`, `"va" + tn::legacy_long_to_a(idim) + "_" +
unknown_name`, `safety_stem + "_prival_" + tn::legacy_long_to_a(idim)`, ...),
and every number index goes through `tn::legacy_long_to_a` (the exact
replacement of the former `long_to_a` scratch). The `calcul_add_item` helper
now takes `const std::string&` and passes `.c_str()` to `post_calcul_name_set`,
which copies into the database's `std::string` name table. There was no
truncation contract: the old `strcpy`/`strcat` chains overflowed `MCHAR`
(undefined behavior) for names longer than `MCHAR-1`; `std::string` removes the
hazard and is identical for every defined case (the generated labels are all
far shorter than `MCHAR`).

`input.cc` converts the text the readers build and keeps the parser token
buffers as `char[]` (their size is part of the parser's limits and messages):

- **Built with `std::string`** — the file names in `input_runtime`
  (`data_file_base + ".run"`), `input_control_input`
  (`tn::legacy_long_to_a(icontrol) + ".dat"`), the gmsh / abaqus / feflow
  readers (`"tochnog_in.msh"`, `"abaqus.inp"`, `"feflow.dac"`/`"feflow.fem"`),
  and the abaqus / feflow element type names `str2` (`"-bar2"`, `"-tria3"`,
  `"-quad4"`, ...). `ifstream::open`, `pri` and `db_number` receive `.c_str()`
  at the boundary (`db_number(str2.c_str()+1)` where the old code passed
  `&str2[1]`).
- **Stays `char[]`** (parser token buffers or callee-written storage):
  - `str`, `str_tmp`, `str_total`, `tmp_str` — local token buffers filled by
    `input_word(..., str, ...)` (reads at most `MCHAR-1` characters and reports
    "Word too long ... maximum allowed length is" from that size); the comma
    scanner splits `str_total` into `str`.
  - `saved_first_value` (`tn::InputState`, `char[MCHAR]`) — holds the
    axisymmetric `-yes`/`-no` token across the index read.
  - `define_words` / `arithmetic_words` — `char*` views into
    `tn::InputState::define_word_storage` / `arithmetic_word_storage`
    (`char[MCHAR_WORDS]` buffers), filled by `strcpy` after a
    `strlen(str) > MCHAR_WORDS-1` guard.
  - `initialization_names[DATA_ITEM_SIZE][MCHAR]` — global storage of the
    initialization record names.
  - `line` — `in.getline(line, MCHAR)` writes into it (abaqus / feflow).
  - `eltype` — token parsed out of the abaqus `*element` keyword with
    `strcpy(eltype, eq+5)` and `strchr(eltype, ',')` in-buffer truncation,
    compared with `strncmp`; kept `char[]` because of the in-buffer mutation.
  - The define expansion `strcpy(str, "-")` / `strcat(str, define_strings...)`
    stays on the `str` token buffer (the define string is appended to a
    `char[MCHAR]` token; the pre-existing overflow contract for define strings
    longer than `MCHAR-1` is unchanged).

## db_records.cc, calcul_force.cc, bounda.cc, initia.cc, database.cc (wave 6 team C)

Wave 6 team C finishes the P5 string-building pass over the remaining
modules outside `print*.cc`, `calcul.cc`, and `input.cc`.

### db_records.cc (~190 DOF name generation sites)

`db_records_initialize()` generates run-time DOF names into the record name
table (`name[MDAT]`). The original code used `strcpy`/`strcat`/`long_to_a`
into fixed `char[MCHAR]` buffers (`basename`, `str`, `tmpname`). The
conversion replaces these with `std::string` building:

- Simple assignments become `basename = "name"`.
- Suffix concatenation (`strcat(basename, "x")`) becomes `basename += "x"`.
- Index appends (`long_to_a(n, str); strcat(basename, str)`) become
  `basename += tn::legacy_long_to_a(n)`.
- Multi-part names (`long_to_a(m, basename); strcat(basename, tmpname)`)
  become `basename = tn::legacy_long_to_a(m) + tmpname`.

The final name is passed to `copy_record_name(idat, basename.c_str())`,
which copies the bytes into the database's `name[record]` `char[MCHAR]`
storage. This keeps the exact bytes written to the `.dbs` format unchanged,
including length limits (the generated names are far shorter than `MCHAR`).

### calcul_force.cc (25 error message sites)

`post_calcul_materi_stress_force_validate()` built error messages in
fixed `char[256]` buffers with `strcpy`/`strcat`/`long_to_a`. Each site
becomes a single `tn::format("...")` call with the exact same printf
formats (`%d` for the element/group indices), passed to `pri(...c_str())`.
The message text, argument order, and formatting are byte-identical to the
original.

### bounda.cc (2 file-name sites)

`bounda_time_smc_read()` and `bounda_time_file_apply()` built file names
`<iboun>.smc` and `<iboun>.bounda` with `strcpy`/`strcat`/`long_to_a`.
They become `std::string filename = tn::legacy_long_to_a(iboun) + ".smc"`
(and `.bounda`), passed to `ifstream::open(filename.c_str())` and `pri(...
filename.c_str())` at the C boundaries.

### initia.cc (no conversion)

The four `strcpy` calls in `initialize()` write empty strings to state
buffers (`ini.data_file`, `ini.data_file_base`,
`ini.initialization_names[]`, `swit_routine_stack[][]`). These are buffer
initialization/clearing, not text building for output. They remain `char[]`
per the rules (state buffers written during initialization).

### database.cc (4 translation sites + 1 remaining `strcpy`)

`db_number()` translates Professional keyword aliases to GNU canonical
names using a `static char translated[MCHAR]` buffer with `strcpy`/`strncat`.
The buffer becomes a local `std::string translated;` with concatenation:
`translated = "force_element_" + std::string(&str[6])` and similar. The
result is passed to `db_number(translated.c_str())` at the boundary.

**Remaining `strcpy` at `database.cc:1099` (`db_calcul_name_code`):**
`strcpy(calcul_name_input[ncalcul_name_input], word);` copies an input word
into the runtime `calcul_name_input` table (a `char[MCHAR]` array inside
`tn::Database`). This is storage population, not text building for output.
The destination is a fixed-size `char[]` buffer in the database's name table,
and the source `word` is guaranteed to be shorter than `MCHAR` by the
preceding `strlen(word)>=MCHAR` check. This `strcpy` remains as `char[]`
per the rules (callee-written storage).

No change to numeric formatting or byte output.

## Verification

- `tests/unit/p5_strings_test.cc` (run by `scripts/unit_tests.sh` after each
  build): `tn::format` against `snprintf` for integer widths, padding, signs,
  `%g`/`%e`/`%.12g`/`%.6f` doubles, negative and large values, empty and
  over-`MCHAR` results; `tn::legacy_long_to_a` against the real `long_to_a`
  including values whose `int` narrowing changes the digits; `tn::capped`
  against `snprintf` truncation at the capacity boundary; the file-name
  chains the modules used to build.
- Wave 5 adds `test_calcul_item_names` (the post_calcul item labels of
  `calcul.cc`) and `test_input_filename` (the reader file names and element
  type names of `input.cc`), pinning the exact bytes. Tester round 1 adds the
  complete PRIVEC, TOTAL, safety and 2D/3D FORCE name sequences, the largest
  defined runtime-filename inputs at the old `MCHAR` boundary, and a live
  `db_number` comparison of `str2.c_str()+1` with the former `&str2[1]` for
  every converted element name. Neither `calcul.cc` nor `input.cc` used
  `strncpy`/`snprintf`, so the converted statements add no truncation point.
  The existing fixed-capacity parser boundaries (`input_word`'s
  `setw(MCHAR)`, `in.getline(line, MCHAR)` and the guarded word stores) stay
  unchanged.
- The factory quick/full gates compare suite and corpus output byte-for-byte
  with the frozen C oracle (2181 inputs); the full gate follows the tester.
- Quick gate `w5-team-c-q1` confirms that `scripts/audit_db_buffers.py`
  exits 0 after the conversion, with counts unchanged from the pre-unit wave 5
  baseline: scanned array_* 1639, db 2478, geometry 60, get_group_data 161,
  msf_element_rule 5; verdicts REVIEW 20, ok 3507, skip 662, unresolved 274.
  This unit changes no database-read buffer, so the counts are unchanged.
- Encodings verified with `file` before/after: `print_g6.cc` stays
  ISO-8859 (byte-level edits only), every other `print*.cc` stays ASCII.

## Differences with the Professional version

None introduced: this is an internal refactoring of the GNU port; all output
bytes, messages and exit statuses are unchanged.

## Pending

- Later port units: the same string-building pass over the remaining modules
  (`miscel.cc`, `math.cc` and the `long_to_a` scratch outside the print
  modules, plus any other text building). P3.7 has closed the print-state
  copies; no print-state `char[]` name buffer remains.
