# adding_a_feature — developer

**Status:** complete

The end-to-end walk-through of adding a feature, from the record to the
documentation. The steps are in the order in which they have to be done: a
record cannot be parsed before it exists, nothing can be tested before it is
consumed, and no unit is finished before the trackers and the checks are
updated. Each step names the file and the function it touches.

## 1. The record

A Tochnog feature is driven by a record. The record has an enum value, a
literal name and a metadata block; the storage itself is generic and needs no
change.

**Append the enum in `tochnog.h` immediately before `LAST_DUMMY`.**

```
  MY_NEW_RECORD,
  LAST_DUMMY }; // keep LAST_DUMMY always the last one
```

Never insert or reorder an existing enum. The `.dbs` output stores the raw
integer value of the record and the arrays of `database.cc` are indexed by it,
so a value inserted in the middle silently changes the output of every unrelated
model. `MDAT` is defined as `LAST_DUMMY+DATA_ITEM_SIZE`, so the enum list must
grow only at its end.

**Add the literal name to `kRecordNames` in `db_records.cc`.** The table is a
`constexpr` array of `RecordName` (`{ long int record; const char *value; }`),
applied in order by `db_records_initialize()` through `copy_record_name()`.
The order matters: a record deliberately registered twice keeps the last
value. Keep related registrations together.

```
  { MY_NEW_RECORD, "my_new_record" },
```

Do not add a generated `node_dof` name to `kRecordNames`; `db_records_initialize()`
computes those names and their `dof_label` values from the dof layout at the end
of the function.

**Set the metadata in `db_records_initialize()`** (in `db_records.cc`, declared
in `db_records.h`). Only the non-default assignments are needed:

| Metadata | Meaning |
|---|---|
| `type` | `INTEGER` or `DOUBLE_PRECISION`; it selects which buffer of `db()` receives the values |
| `data_length` | number of values per index; the buffer of every caller must hold at least this many |
| `fixed_length` | 0 when the stored length of an index may be shorter than `data_length` |
| `data_class` | the record class the parser and the print modules use to group it |
| `data_required` | the record that must be present first, or -1 |
| `external` | 0 when the record is internal to the program, 1 when it also belongs to the data file |
| `no_index` | 1 for a record read at index 0 only |
| `print_only` | legacy print-only flag, exposed by `db_print_only()` |
| `version_all` | 1 when the record may be read at a version other than `VERSION_NORMAL` |
| `variable_length` | 1 when the stored length may grow past `data_length` |

The defaults are set before `db_records_initialize()` runs, by `db_initialize()`
in `database.cc`, which forwards to `Database::initialize()` in `db_storage.h`.
They are: `version_all = 0`, `data_class = -1`, `data_required = -1`,
`data_length = 0` (used as at least 1), `external = 1`, `fixed_length = 1`,
`no_index = 0`, `type = 0`, `print_only = 0` and `variable_length = 0`.
`Database::initialize()` then calls `db_records_initialize()` and builds the
name lookup index `db_name_index` only after every static and generated name is
in place. A record whose name the index does not hold is not recognised by the
parser. The full source layout is in [record_table](record_table.md).

## 2. The parser

`input()` in `input.cc` reads the input file in two parts: the initialization
part, up to `end_initia`, and the data part, up to `end_data`. In both parts a
word is resolved to a record with `db_number()`.

`db_number()` in `database.cc` is the single name resolver. It first maps a
small set of exact aliases, including `mesh` to `OPTIONS_MESH` and `nonlocal`
to `OPTIONS_NONLOCAL`. It then looks the string up in `db_name_index`, or falls
back to the linear scan of `name[]` when that index is not ready. Only when the
name is still unknown does it apply the other Professional-to-GNU translations,
including the `force_edge_*` to `force_element_edge_*` and `force_volume_*` to
`force_element_volume_*` prefixes.

Two rules follow:

- A new keyword whose literal name is the canonical name needs no parser code at
  all: the name in `kRecordNames` is enough.
- A Professional spelling of an existing canonical record is one more branch in
  `db_number()`, next to the aliases above. It must be resolved there and not at
  the point where the keyword is read, because `input.cc` also calls `db_number()`
  to detect the end of a value list (`db_number(str) >= 0` means the next keyword
  has started), and a translation applied in only one of the two places breaks
  the reading of the values.

`db_records.h` is the internal interface between the storage engine and the
record definitions: it declares the metadata arrays (`type`, `name`, `external`,
`data_length`, `fixed_length`, `data_class`, `data_required`, `print_only`,
`version_all`, `no_index`, `variable_length`) and `db_records_initialize()`.
Both `database.cc` and `db_records.cc` include it. Values that are computed from
run-time data belong in `db_records_initialize()` as statements, not in the
static name table.

## 3. The consumer

The record only becomes a feature where it is read at run time. Find the module
that owns the physics or the control flow and read the record there:

- `db_get( RECORD, index, buffer, length )` for a record that must exist, which
  stops the run with `db_error()` when the index is missing; `db_get_if_exists()`
  when the absence of the record has a default behaviour;
- `get_group_data()` for the per-element-group records the element loop reads;
- `db_put()` to write a record, `VERSION_NEW` when the value belongs to the
  current iteration.

Element-level records are read in `elem.cc`, geometry records in `geometry.cc`,
boundary conditions in `bounda.cc`, control records in `top.cc`. Give the
reading buffer the full `data_length` of the record; a shorter local buffer is a
stack overflow that only the optimized build exposes, and the audit of section 7
reports it. If the consumer runs in the worker pool, the record may only be
allocated before the dispatch and only be updated inside the data lock: the
rules are in [threading](threading.md).

## 4. The tests

Two kinds of test, for two different questions.

**An input in `validation-suite/test-2026/`.** The input carries its own
expectation as `target_item` and `target_value` records, which `exit_tn()` in
`miscel.cc` checks at the end of the run; a failed target makes the run exit
non-zero. A normal test is registered in `scripts/build_safe.sh` with one line:

```
run_ok "$T2026" my_new_record1
```

An input that must stop with an error is registered with `expected_error_ok`
instead and marks its expectation in its comment with `EXPECTED_ERROR: <text>`
plus, when relevant, `EXPECTED_FILE`, `NOT_EXPECTED_FILE` and `NOT_EXPECTED`.
The check requires exit status 1 and the marker text as a fixed substring of
the output. The whole registration
mechanism is described in [build_and_test](build_and_test.md).

**A C++ unit test in `tests/unit/`** when the behaviour is a contract of a
function rather than a model result: a parser branch, a helper, the layout of a
run state struct. `scripts/unit_tests.sh` compiles and runs every
`tests/unit/*.cc`, so a new file is a new test without registration. It proves
the function contract in process; it is not output evidence.

## 5. The documentation

`AGENTS.md` requires the feature to be documented in the same work unit, in two
places, following `ProjectDocs/style/documentation-style.md`:

- `ProjectDocs/manual-user/<keyword>.md`: what the keyword does, why it is
  useful, its input syntax, the meaning of every parameter and a minimal
  example input. The heading names are the canonical user headings
  (`Description`, `Syntax`, `Parameters`, `Example`, `Output`, `Notes`,
  `Differences with the Professional version`, `See also`, `History`). A user
  example is a complete input from `echo -no` to `end_data` in a `tochnog`
  fence, because the documentation examples are extracted and run.
- `ProjectDocs/manual-developer/<keyword>.md`: where it is implemented (file
  and function, never a line number), how it works, the external libraries, the
  hardcoded parameters, the pending refactorings and the tests that cover it.
  The canonical developer headings are `Where`, `Implementation`,
  `External dependencies`, `Hardcoded parameters`, `Pending refactorings`,
  `Verification`, `Differences with the Professional version`, `See also`,
  `History`.

Then add the index line of each page to `ProjectDocs/manual-user/README.md` and
`ProjectDocs/manual-developer/README.md`. Both files are in the same directory
as the pages they index, so the links are relative.

## 6. The convergence trackers

`AGENTS.md` also requires the feature to be tracked against Tochnog
Professional:

- `ProjectDocs/SEGUIMIENTO-CONVERGENCIA.md`: move the feature to done and add a
  row to the verification log that says how the feature was verified (the
  Professional example it was compared with, or the dedicated test when there is
  none). A feature that is deliberately not implemented goes to the discarded
  table with its reason.
- `ProjectDocs/DIVERGENCES-PROFESSIONAL.md`: every divergence, deliberate, known
  or pending, with its identifier. The feature pages of both manuals quote the
  same identifier in their "Differences with the Professional version" section.

## 7. The checks to run before the change is finished

1. `python3 scripts/audit_db_buffers.py` — exits 1 when a scratch buffer is
   shorter than the record it receives. Mandatory after adding a `db()` or
   `get_group_data()` call.
2. `scripts/build_safe.sh --clean` — clean build, the C++ unit tests, and the
   internal suite with the new input registered.
3. `scripts/output_baseline.sh run` and `scripts/output_baseline.sh compare` —
   the exit status, the standard output and every written file must be
   byte-identical. A new record that no existing input uses, or a new keyword
   that no existing input contains, must not change the output of the suite.
4. `python3 scripts/docs/check_pages.py --strict` on the new pages of
   `ProjectDocs/manual-user/` and `ProjectDocs/manual-developer/`, which fails
   on a broken link, an unknown `##` heading on a feature page and a line
   reference. The architecture pages of `ProjectDocs/manual-developer/` are
   checked with `--architecture`.

## History

This page was written for the developer manual as the walk-through of a new
record, keyword, consumer, test and documentation unit in the current tree.
