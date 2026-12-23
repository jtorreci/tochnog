# String building (P5)

Status: wave 3 team D (`port/w3-team-d`), the wave 4 P3.7 closeout, and
wave 5 team C (`port/w5-team-c`), and wave 6 team C (`port/w6-team-c`), and
wave 7 team B (`port/w7-team-b`), milestone M15/P5 of
`ProjectDocs/MODERNIZATION-MILESTONES.md` Part 2. Scope: the output writers `print*.cc` (wave 3/4), the text built in `calcul.cc` and `input.cc` (wave 5), and the text built in `db_records.cc`, `calcul_force.cc`, `bounda.cc`, `initia.cc`, and `database.cc` (wave 6), and the remaining modules `tn_run.cc`, `mesh_gid.cc`, `rotate3d.cc`, `safety_slip.cc`, `force.cc`, `distri.cc`, `so_linear.cc`, and `math.cc` (wave 7).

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

## Wave 7 team B: the remaining modules (tn_run.cc, mesh_gid.cc,
rotate3d.cc, safety_slip.cc, force.cc, distri.cc, so_linear.cc, math.cc)

This unit completes the P5 string-building pass over every module outside
the parser tokens that wave 5 kept in `input.cc`.

### What changed

| Module | Sites | Replacement | Boundary |
|--------|-------|-------------|----------|
| `tn_run.cc` | 3 (`strcpy` of `data_file`) | `std::string` capped copy into `ini.data_file` | `ini.data_file` is `char[MCHAR]` state |
| `mesh_gid.cc` | 1 (`long_to_a` + `strcat`) | `tn::legacy_long_to_a` + `std::string` capped copy | `filename` `char[MCHAR]` for `fopen`/`system` |
| `rotate3d.cc` | 3 (`strncpy`/`strcpy`/`strcat`) | `tn::capped(tn::format(...))` + `array_move` | `rotate3d_program`, `main_file`, `mesh_file` `char[]` |
| `safety_slip.cc` | 1 (`long_to_a` + `strcat`) | `tn::legacy_long_to_a` + `std::string` copy (no cap: record index always fits) | `filename` `char[MCHAR]` for `ifstream`/`pri` |
| `force.cc` | 1 (`long_to_a` + `strcat`) | `tn::legacy_long_to_a` + `std::string` copy (no cap: record index always fits) | `filename` `char[MCHAR]` for `ifstream`/`pri` |
| `distri.cc` | 2 (`strcpy` + `str` prefix check) | `db_name` → `std::string` prefix check | no boundary, internal logic |
| `so_linear.cc` | 1 (`strcpy` of literal) | `std::string cdum = "none"` + `.data()` | `ksptype`/`pctype` `char*` for PETSc (`solve_iterative_petsc` takes `char*`) |

### What stays `char[]` and why

- **`tn_run.cc`**: `ini.data_file` and `ini.data_file_base` are state buffers in
  `tn::InitState`; the embedded boundary (`tn::run_main`) receives them as
  `char[]`. The conversion builds `std::string` and copies with `array_move`
  into the fixed buffers, keeping their exact bytes and truncation.
- **`rotate3d.cc`**: `rotate3d_program`, `main_file`, `mesh_file`,
  `rotate3d_file` are static `char[]` buffers used by the 3D rotation
  sub-process. They stay `char[]` because `fopen`, `ofstream` and the
  `rotate3d_program_put` interface expect `char*`.
- **`mesh_gid.cc`**: `filename` and `command` are local `char[MCHAR]` buffers
  passed to `fopen`, `system`, `mesh_gid_copy_file`. The built `std::string`
  is copied into them at the boundary.
- **`safety_slip.cc`**: `filename` and `header` are local `char[MCHAR]`
  buffers; `header` is filled by `ifstream::width`/`operator>>` (callee
  writes), so it stays `char[]`. `filename` receives the built string copy.
- **`force.cc`**: `filename` is a local `char[MCHAR]` for `ifstream`/`pri`.
- **`distri.cc`**: The `str` buffer was only used to check a `"group"`
  prefix via `str[0]..str[4]`. The conversion uses `std::string::size()`
  and indexing, eliminating the buffer entirely.
- **`so_linear.cc`**: The `cdum` buffer held the literal `"none"` to
  initialize two `char*` pointers for PETSc. It becomes a local
  `std::string` whose `.data()` is taken immediately (the boundary
  `solve_iterative_petsc` takes `char*`, not `const char*`); no `char[]`
  storage remains for this purpose.
- **`math.cc`**: `string_reverse` and `itoa` are low-level utilities that
  take `char[]` and write into it (callee-written storage). They are used
  by `input.cc` (token building) and `miscel.cc`. Per the rules, buffers a
  callee writes into stay `char[]`. The `strcpy(s, str)` in `string_reverse`
  is the in-place reversal copy and remains unchanged.

### Truncation contracts preserved

- `tn_run.cc`: `data_file` and `data_file_base` are `MCHAR` and `MCHAR`
  respectively. The `tn::capped(..., sizeof(buffer))` call reproduces the
  former implicit truncation of the fixed buffer.
- `mesh_gid.cc`: `filename` is `MCHAR`; `tn::capped(..., sizeof(filename))`
  preserves the `snprintf`-style truncation.
- `rotate3d.cc`: `rotate3d_program` (`PATH_MAX`), `main_file`/`mesh_file`
  (`MCHAR`), `rotate3d_file` (`MCHAR`). Each uses `tn::capped` with the
  destination buffer size.
- `safety_slip.cc`: `filename` is `MCHAR`; the value is a record index
  narrowed to `int`, so `legacy_long_to_a(z.index) + ".grd"` always fits
  well under `MCHAR` and no truncation can occur (the former `strcpy` +
  `strcat` also never truncated).
- `force.cc`: `filename` is `MCHAR`; same as `safety_slip.cc`: the `iforce`
  record index plus the 6-byte `.force` suffix always fits, so there is no
  truncation to preserve.

## Repository-wide inventory of remaining `strcpy` / `strcat` / `sprintf`

After this unit, the following `str*` calls remain in the codebase outside
the parser tokens (all are storage initialization, callee-written buffers,
or parser token handling — not text building for output):

| File | Line | Call | Reason it stays `char[]` |
|------|------|------|--------------------------|
| `initia.cc` | 76 | `strcpy(ini.data_file, "")` | State buffer initialization |
| `initia.cc` | 77 | `strcpy(ini.data_file_base, "")` | State buffer initialization |
| `initia.cc` | 80 | `strcpy(ini.initialization_names[i], "")` | Global name table initialization |
| `initia.cc` | 82 | `strcpy(swit_routine_stack[i], "")` | Global switch stack initialization |
| `miscel.cc` | 190 | `strcpy(swit_routine_stack[i+1], swit_routine_stack[i])` | Stack shift (state mutation) |
| `database.cc` | 1099 | `strcpy(calcul_name_input[ncalcul_name_input], word)` | Runtime name table population (callee storage) |
| `input.cc` | 181 | `strcpy(str, "")` | Parser token buffer initialization |
| `input.cc` | 207 | `strcpy(str, "materi_history_variables")` | Parser token literal assignment |
| `input.cc` | 209 | `strcpy(str, "materi_strainenergy")` | Parser token literal assignment |
| `input.cc` | 215 | `strcpy(ini.initialization_names[ninitia-1], str)` | Global name table population |
| `input.cc` | 1099 | `strcpy(saved_first_value, str)` | Axisymmetric token carry-over (state) |
| `input.cc` | 1121 | `strcpy(str_total, saved_first_value)` | Parser token buffer copy |
| `input.cc` | 1570 | `strcpy(define_words[ndefine], str)` | Define word storage population |
| `input.cc` | 1672 | `strcpy(arithmetic_words[narithmetic], str)` | Arithmetic word storage population |
| `input.cc` | 1866 | `strcpy(str_tmp, &str[0])` | Define expansion token buffer copy |
| `input.cc` | 1871 | `strcpy(str_tmp, &str[1])` | Define expansion token buffer copy |
| `input.cc` | 1883 | `strcpy(str, "-")` | Define expansion prefix on token buffer |
| `input.cc` | 1885 | `strcpy(str, "")` | Define expansion token buffer clear |
| `input.cc` | 1886 | `strcat(str, define_strings[idefine][istring].c_str())` | Define expansion on token buffer |
| `input.cc` | 1973 | `strcpy(tmp_str, str)` | Define expansion token buffer copy |
| `input.cc` | 1974 | `strcpy(str, &tmp_str[i+1])` | Define expansion token buffer copy |
| `input.cc` | 2045 | `strcpy(str, "")` | Parser token buffer initialization |
| `input.cc` | 2407 | `strcpy(eltype, "")` | Abaqus element type token init |
| `input.cc` | 2409 | `strcpy(eltype, eq+5)` | Abaqus element type token extract (in-buffer) |
| `math.cc` | 961 | `strcpy(s, str)` | `string_reverse` in-place reversal (callee utility) |

No numeric formatting or output byte changes are introduced by any of the
above.

## Differences with the Professional version

None introduced: this is an internal refactoring of the GNU port; all output
bytes, messages and exit statuses are unchanged.

## Pending

- The P5 string-building pass is complete. Every text-building `strcpy` /
  `strcat` / `sprintf` site is now `std::string`; the calls left in the
  inventory above are parser tokens, state-mutation stack shifts, name-table
  population and callee-written utilities, none of which builds output text.
  (`miscel.cc`'s second switch-stack site became a `std::memcpy` in wave 7
  team A.) P3.7 has closed the print-state copies; no print-state `char[]`
  name buffer remains.