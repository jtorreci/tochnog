# database_model — developer

**Status:** complete

Every keyword of an input file is a record of the database. This page describes the model: the
records and their metadata, the free function `db()` and its tasks, the storage behind the records,
the versions and the layout of the unknowns of a node. It describes the current state of the C++ port.

## The records

A record is identified by its number, which is the position of its name in the schema. The names and
the metadata live in `db_records.cc`, the storage engine in `database.cc`, and the shared interface
between the two in `db_records.h`.

The record numbers are the enum of `tochnog.h`. The list ends with `LAST_DUMMY`, which is the first
free number: the numbers of the run-generated dof names start there and are computed at run time, so
they never occupy a number of the schema.

The literal names are the table `kRecordNames` of `db_records.cc`, a static list of pairs of a record
number and its name, in their original order. A record that appears twice in the table is
intentional: the table is applied in order and the last assignment wins.

`db_records_initialize()` fills the metadata of every record:

| Field | Meaning |
|---|---|
| `type` | `INTEGER` or `DOUBLE_PRECISION`; it decides which of the two dense storages holds the values. |
| `data_length` | The number of values of one record. It is the maximum when `fixed_length` is zero. |
| `fixed_length` | Zero when the records of this kind may have different lengths. |
| `data_class` | The family of the record: `ELEMENT`, `NODE`, `CONTROL`, `MATERI`, `POST`, `FORCE`, `GROUNDFLOW`, `CONDIF`, `GEOMETRY`, `BOUNDA`, `AREA`, `CONTACT`, `SLIDE`, `TRUSS`, `BEAM`, `SPRING`, `MAXWELL`, `TENDON`, `PRINT`, `GROUP_TYPE`, `DOF`, `DEPENDENCY`, `TIME`, `TARGET`, `CALCUL`, `VOLUME` and others. |
| `data_required` | The record that must be present for this one to be meaningful. |
| `external` | Zero when the record is internal and one when it also belongs to the data file. |
| `no_index` | One when the record carries no index: it has a single instance. |
| `print_only` | Legacy schema flag: one marks the record as print-only; `db_print_only()` exposes it. |
| `version_all` | One when the record has versions, zero when it only exists in the normal version. |
| `variable_length` | One when the record may be longer than `data_length`. |

`db_initialize()` in `database.cc` sets the defaults before `db_records_initialize()` runs:
`data_length` zero (later normalised to at least one), `fixed_length` one, `external` one,
`no_index` zero, `type` zero, `data_class` minus one, `data_required` minus one, `print_only` zero,
`version_all` zero and `variable_length` zero.

### The name lookup

`db_number()` in `database.cc` resolves the keyword of an input line into a record number. It first
maps a small set of exact aliases, such as `mesh` to `OPTIONS_MESH` and `nonlocal` to
`OPTIONS_NONLOCAL`. It then consults the name index, or scans `name[]` when that index is not ready.
If the name is still unknown, it applies the remaining compatibility translations, including the
`force_edge_*` and `force_volume_*` prefixes, and resolves the translated name. A keyword that stays
unknown returns a negative number and the parser reports it.

The index that maps a name to its record is built once, after every name is present, and is cached in
the `db_name_index` member of the database; the flag `db_name_index_ready` says whether it is valid.

The families of records are also found by name: `db_partialname()` returns one when the name of a
record contains a substring, `db_partialname_any()` returns one when any record whose name contains
the substring is in use, and `db_partialname_any_index()` does the same for one index. The control
loop uses them to detect the `control_` records of an index.

### The names of the unknowns

The unknowns of the nodes have no literal name: they depend on the material and on the fields of the
model. `db_records_initialize()` computes their names and their `dof_label` values from the type of
the unknown, the number of dimensions, the number of primary unknowns, the number of derivatives and
the offsets of the run, and stores them from `LAST_DUMMY` on.

## `db()` and its tasks

`db()` is the single entry point of the storage. Its signature is:

```
long int db( long int idat, long int index, long int *ival,
             double *dval, long int &length, long int version,
             long int task );
```

The task decides what the call does:

| Task | Meaning |
|---|---|
| `GET` | Read the record. The record must exist, or the call stops with the record name and the index. The read flag of the record is set, and `length` receives the length of the record. |
| `GET_IF_EXISTS` | Read the record when it exists. When it does not, `length` becomes zero and the call returns zero without an error. |
| `GET_AND_CHECK` | Read the record and check that its length is the length the caller announced. |
| `PUT` | Write the record. The length must be at least one, the index must be zero for a record without index, and the length must fit the record, unless the record allows a variable length. |

The typed wrappers `db_get()`, `db_get_if_exists()`, `db_get_check()`, `db_put()` and
`db_get_vec<T>()` in `database.cc` do the same with a checked value type and a fixed signature; they
are the preferred form in new code. Their buffer rules are in
[db_buffer_contract](db_buffer_contract.md).

A read of a record that is an integer record fills `ival`; a read of a double record fills `dval`.
The other pointer is ignored.

```c
long int length = 0;
double value[MUKNWN];

// The record exists: the call stops with its name and index otherwise.
// The buffer must hold the whole record, so MUKNWN values.
db_get( NODE_DOF, inod, value, length );

// The record may be absent: length becomes zero.
db_get_if_exists( CONTROL_PRINT_GID, icontrol, value, length );
```

## The storage

The values of the records live in the `database` member of the run context, declared in
`db_storage.h`:

- `dbl_data[MDAT][MVERSION]` and `int_data[MDAT][MVERSION]` hold the dense values, one vector per
  record and version;
- `max_index[MDAT][MVERSION]` holds the highest index in use per record and version;
- `db_read[MDAT]` holds the read flag of every record;
- `db_long` and `db_long_int` hold the records that are longer than their `data_length`; their
  `LongKey` pairs `data_number * MVERSION + version` with the index.

The logical size of a dense vector is `(1 + max_index) * data_length`: the index zero is the record
without an element, so the vector holds one slot more than the number of elements. A record that may
grow keeps the legacy growth of about ten percent, with at least one free index.

The values that no record has written yet are the sentinels: `LONG_MIN` for an integer record and
`DBL_MAX` for a double record. For a fixed-length record, `db_len()` returns `data_length` directly.
Only a record with `fixed_length == 0` needs a sentinel search: its first sentinel terminates the
stored values, so a shorter record must keep that terminator. `db()` writes the terminator and clears
the stale tail of a longer previous record.

`db_int()` and `db_dbl()` return a pointer into the dense storage of a record, so a caller reads and
writes the values in place. The pointer is invalidated when the storage grows, exactly as the
reallocation of the former array invalidated it; a caller that keeps a pointer must reacquire it
after an allocation or a deletion.

A record whose length exceeds its `data_length` keeps its first `data_length` values in the dense
slot and its complete values in the long storage. Such a record cannot be read with `db()` and
`db_get()`; it is read with `db_get_vec<T>()`.

The rule for the buffers of the callers, and the audit that checks it, are in
[db_buffer_contract](db_buffer_contract.md). The ownership of the storage and its reset boundary are
in [database_storage](database_storage.md).

## The versions

A record may have several versions, and the version tells which state of the calculation it holds:

| Version | Meaning |
|---|---|
| `VERSION_NORMAL` | The current state of the run, at the time `t`. |
| `VERSION_START` | The state at the start of the calculation. |
| `VERSION_NEW` | The state of the next step, at the time `t + dt`. At the end of a step the run copies it into the normal version and deletes it. |
| `VERSION_TMP` | A scratch version used by several routines. |
| `VERSION_NEW_MESH_TMP` | A scratch version used by `new_mesh`. |
| `VERSION_NEW_MESH_GENERATED` | The generated mesh of `new_mesh`. |
| `VERSION_PRINT` | The mesh used for the print. |
| `VERSION_MACRO` | The mesh used by the tensor macros. |
| `VERSION_EXTRUDE` | The mesh used by the extrusion. |

`MVERSION` is the number of versions. A record whose `version_all` flag is zero only exists in the
normal version, and `db()` refuses any other version for it.

`db_version_copy()` copies a version into another one, `db_version_copy_data()` copies one record
only, and `db_version_delete()` releases a version.

## The layout of the unknowns

The unknowns of the nodes are the primary unknowns and, optionally, their derivatives.

- `npuknwn` is the number of primary unknowns of a node.
- `nder` is the number of slots each primary unknown occupies: one when the `derivatives` keyword is
  absent, and `1 + ndim + 1` when it is present.
- `nuknwn` is the total number of slots of a node: `nuknwn = npuknwn * nder`.

The record `NODE_DOF` of a node holds `nuknwn` values. The value of the primary unknown `ipuknwn`
is at the slot `ipuknwn * nder` of that record, and the derivatives of that unknown follow in the
next slots of its block. The records of the right-hand side, the left-hand side and the bounded
flags are shorter: they hold `npuknwn` values, one per primary unknown.

The initialization part of the input file builds this layout. Each keyword reserves its unknowns and
stores the offset in a member of `tn::InitState`; the offsets are the `*_indx` members:

| Offset | Unknown |
|---|---|
| `vel_indx` | The velocity components. |
| `dis_indx` | The displacement components. |
| `dis_rel_indx` | The relative displacement components. |
| `acc_indx` | The acceleration components. |
| `stres_indx` | The six stress components; the component `k` is at `stres_indx + k * nder`. |
| `epp_indx`, `ept_indx`, `epe_indx`, `epi_indx` | The plastic strain components. |
| `pres_indx` | The groundwater pore pressure. |
| `gvel_indx` | The groundwater velocity components. |
| `gsat_indx` | The groundwater saturation. |
| `temp_indx` | The temperature of the heat conduction. |
| `rot_indx` | The rotation of the beam elements. |
| `hisv_indx` | The history variables of the material. |
| `kap_indx`, `kapsh_indx` | The plastic hardening variables. |
| `cap1_indx`, `phimob_indx`, `rho_indx`, `sph_indx` | The material state variables. |

The parser fills `dof_type` with the type of each unknown, `dof_principal` with its principal number
and `dof_scal_vec_mat` with its shape. It passes `dof_type` and `dof_label` to `db_initialize()`;
`db_records_initialize()` uses the type and the run's layout to compute the names and fill
`dof_label`. After initialization, `input()` stores the principal numbers and shapes in the
`DOF_PRINCIPAL` and `DOF_SCAL_VEC_MAT` records.

```c
// The offset of the velocity of the first dimension, and the value of the
// velocity of the second dimension of the same node.
long int ind = ini.vel_indx + 1 * ini.nder;
double *node_dof = db_dbl( NODE_DOF, inod, VERSION_NORMAL );
double velocity = node_dof[ind];
```

The limits of the layout are the constants of `tochnog.h`: `MPUKNWN` and `MUKNWN` bound the number
of primary and of total unknowns, and `DATA_ITEM_SIZE` bounds the length of a record.

## Where to read next

- [record_table](record_table.md) — the procedure to add a record and the metadata of the schema.
- [database_storage](database_storage.md) — the ownership of the storage and its reset boundary.
- [db_buffer_contract](db_buffer_contract.md) — how to size the buffers of a database call.
- [init_state](init_state.md) — the switches and the offsets of the initialization part.
- [adding_a_feature](adding_a_feature.md) — the walk-through of a new keyword, from the record to
  the documentation.

## History

This page was written for the developer manual of the GNU port, to replace the absence of a page
that described the record model.
