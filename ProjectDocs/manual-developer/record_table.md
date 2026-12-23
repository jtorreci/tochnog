# Record table and database initialization — developer

**Status:** complete

Internal architecture, with no user-visible keyword or output change. The
record administration is defined separately from the run-owned dense database
storage.

## Source layout

- `database.cc` defines the shared record-schema arrays and the free database
  API for allocation, access and versioning. `tn::Database`, declared in
  `db_storage.h` and owned by `tn::RunContext`, owns the dense and long-record
  storage, the allocation maxima, the read flags, the name lookup index and the
  calculated names. `db_initialize()` forwards to `Database::initialize()`,
  which resets the administration defaults, calls `db_records_initialize()` and
  builds the name lookup index only after every static and generated name is
  present.
- `db_records.cc` defines the records in `db_records_initialize()`. Literal
  names are static data in the file-local `kRecordNames` table. The remaining
  statements set `type`, `data_length`, `fixed_length`, `data_class`,
  `data_required`, `external`, `no_index`, `print_only`, `version_all`, and
  `variable_length` as before.
- `db_records.h` is the internal interface shared by those two translation
  units. It declares the existing administration arrays; it is not a public
  API and does not change the declarations in `tochnog.h`.
- The makefile compiles and links `db_records.cc`.

The run-time representation is unchanged: `name` is still
`char name[MDAT][MCHAR]`, and the metadata arrays still contain `long int`
values indexed by the record enum. `copy_record_name()` copies the source
bytes, including the terminating null, with `std::copy_n` and `std::strlen`.
There are no `strcpy(name[...])` calls. The static table retains the original
assignment order, including repeated entries whose later value overrides an
earlier one.

## Adding or changing a record

1. Append a new record enum in `tochnog.h` immediately before `LAST_DUMMY`.
   Never insert or reorder existing record enums: `.dbs` files store their
   raw integer values, so doing either changes unrelated model output.
2. Add `{ RECORD_ENUM, "record_name" }` to `kRecordNames` in `db_records.cc`.
   Keep related registrations together. If a record deliberately has several
   literal assignments, retain their order because the last assignment wins.
3. Add the record's non-default metadata assignments to
   `db_records_initialize()`. The defaults set by `db_initialize()` are:
   `data_length = 0` (later normalized to at least 1), `fixed_length = 1`,
   `external = 1`, `no_index = 0`, `type = 0`, `data_class = -1`,
   `data_required = -1`, `print_only = 0`, `version_all = 0`, and
   `variable_length = 0`.
4. Keep `data_length` large enough for every fixed-size caller. Run
   `python3 scripts/audit_db_buffers.py` after adding database or array calls;
   the audit reads metadata from both `database.cc` and `db_records.cc`.
5. Document any user-visible record in the user and developer manuals and in
   the convergence tracking documents, as required by `AGENTS.md`.

Do not add generated `node_dof` names to `kRecordNames`. Starting at
`LAST_DUMMY`, `db_records_initialize()` still computes those names and the
corresponding `dof_label` values from `dof_type`, `ndim`, `npuknwn`, `nder`,
`derivatives`, and the material/unknown index globals. Values depending on
run-time data remain ordinary statements for the same reason.

## Implementation details and verification

The schema implementation uses the standard C++ `<algorithm>` and `<cstring>`
headers. `MDAT`, `MCHAR`, `DATA_ITEM_SIZE`, and the existing metadata defaults
remain hardcoded in their original locations. The factory gate remains the
authoritative suite, unit-test, audit, and frozen-C output check.

## Pending refactoring

The metadata fields other than names are still explicit procedural
assignments rather than static records. The internal
`extern` arrays of the schema stay in `database.cc` and are declared in
`db_records.h`: they are the shared interface of the schema, and `tn::Database`
deliberately does not copy them, because the run owns the values of the records
and not their description. The ownership of the values is in
[database_storage](database_storage.md), and the whole model is in
[database_model](database_model.md). No record enum, `.dbs` layout, dense
storage layout, or output formatting is changed.

## Differences with the Professional version

None. This is an internal GNU source-layout refactoring only.

## History

The record administration was separated from the dense database storage
engine during the P5/P6 source-layout work. The old and new initializers were
compared in an isolated differential probe under five scenarios: default
initialization, 3D generated dofs with derivatives, 2D beam rotation, and every
run-time dof-name branch with both history-name variants. For each scenario,
all administration arrays, all `MCHAR` bytes of every name, `max_index`,
`db_read`, and `dof_label` were byte-identical (522,568 compared bytes per
scenario). The stage it belongs to is in [the plan](p3_database_plan.md).
