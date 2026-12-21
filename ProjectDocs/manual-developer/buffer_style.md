# Buffer style for database reads (C209 T12 analysis, 2026-12-21)

Why some compile-time limits stay fixed and which idiom each kind of
buffer uses, so the code follows one rule instead of a mix. Counts from
the T12 map (grep, about +-5); hot = called per element, integration point
or node inside `parallel_sys_routine` loops.

## Current mix

| Idiom | Count |
|---|---|
| `x[DATA_ITEM_SIZE]` stack buffer | 210 (about 81 hot, 129 cold) |
| `get_new<long int / double>(DATA_ITEM_SIZE)` + `delete[]` | about 80 (cold) |
| `db_get` / `db_get_if_exists` / `db_get_check` (caller buffer) | 1921 |
| `db_get_vec<T>` / `db_get_vec_if_exists<T>` | 37 |
| `db_int` / `db_dbl` pointers into the storage | 567 |
| legacy `db(...)` (generic, both types) | about 51 |
| fixed `[MDIM]` / `[MSTRAIN]` / `[MNOL]` / `[MUKNWN]` stack arrays | about 1436 |

## The rule

1. Record of a fixed short length (1 to about 24 values, `MTYPE`,
   `MTENDON`, `nprinc`): an exact-size array or a scalar, not
   `DATA_ITEM_SIZE` (about 44 of 122 sampled reads; e.g. `condif.cc:126`
   length 1, `damage.cc:46` length 6, `conspr.cc:154` length 3).
2. Record of variable length read in cold code (input, setup, mesh,
   once per step, print): `db_get_vec<T>` / `db_get_vec_if_exists<T>`
   (whole record, no cap, RAII).
3. Record of variable length read in hot code: a `[DATA_ITEM_SIZE]` stack
   buffer stays (no heap allocation per integration point; `set_stress`
   alone has 11 such buffers).
4. Read-only access to a stored record in hot code: `db_dbl` / `db_int`
   pointers stay.
5. Generic code that handles both value types: `db()` stays.

## Per limit

| Limit | Role | Decision |
|---|---|---|
| `DATA_ITEM_SIZE` (190) | storage stride of 305 records (`data_ptr = data_length*index`), caller-buffer contract, user messages (`database.cc` "reads at most DATA_ITEM_SIZE values", `input.cc:201`, `so.cc:1131`, `rotate3d.cc:395`) | storage stride stays (dense storage, `.dbs`); buffers follow the rule above |
| `MTENDON` (10) | stored per-element stride of `ELEMENT_TENDON_*`, two hot `[MTENDON]` arrays in `tendons()` | stays (storage, hot) |
| `SAFETY_SLIP_MPOINT` (10000) | input cap only: storage is resized to the real count (`db_data_length_put`, `safety_slip.cc:909`), buffers already heap | stays as the input cap; removing it accepts larger input (owner decision) |
| `MSTRING` (800, `input.cc`) | define strings: 200 x 800 `new char[60]` at start-up (160000 allocations, about 9.6 MB) | done (T14): per-define growing `std::vector<std::string>`, `mstring` input limit and messages kept |
| `MCALCUL_ITEM` (16) | not a buffer: values of one post_calcul item, growth step of the stored calcul records | stays |

## Applied (T13, 2026-12-21)

The rule was applied to the cold code (setup, mesh, control, print and
once-per-step post code; `stress.cc`, `materi.cc`, the other hot kernels,
`tendons()` and every function reached from a `parallel_*` routine were
not touched):

- rule 1, exact size: 30 buffers (`[1+MNOL]` for `ELEMENT`, `[MTENDON]`
  and `[MTENDON*2*MDIM]` / `[MTENDON*MDIM]` in `tendon_distribute`,
  `[MTYPE]` for `GROUP_TYPE`, `[2]` / `[3]` / `[6]` / `[24]` records,
  `[MUKNWN]` for `DOF_LABEL`); a runtime length (`2*ndim+1`,
  `MTENDON*2*ndim`) uses its `MDIM` bound;
- rule 2, `db_get_vec` / `db_get_vec_if_exists`: 78 buffers in 30 files;
  a default the old code left in the buffer is now explicit (`resize( 4,
  0. )`, `push_back( -ALL )`, `1.` for a missing factor);
- 4 dead `get_new_*(DATA_ITEM_SIZE)` allocations removed.

Left on purpose (rule 3, or because a vector would change behaviour):
scratch and put buffers indexed by group or loop bound, buffers shared by
records chosen at run time (`data.cc`, `mesh_gid.cc`, `top.cc` print
`ival`, `print_interface_stress.cc` `values`), buffers written past the
stored length before the put (`tendon_split_element`,
`element_distribute_values`, `print_dl.cc` `coordinates`), the
`print.cc` / `print_db.cc` filter whose absent record leaves length 0
with `-all` in `[0]`, geometry pairs passed to `geometry()` that reads two
values whatever the stored length, `mesh_remove.cc` `list` (reads
`list[1]` with a one-value record) and the static per-set state of
`print_hi.cc` / `print_gi.cc`. The list with reasons is in the C209 log
(L17).

## Allocation and array helpers (T8, 2026-12-21)

- `get_new<T>( n )` (`tochnog.h`) replaces `get_new_int`, `get_new_dbl`,
  `get_new_char` and `get_new_int_short`: `new T[n]`, at least one
  element, released with `delete[]`. A failed allocation throws
  `std::bad_alloc` as before (the old `NULL` check and the
  `USE_EXCEPTIONS` branch could never run).
- `array_set( ptr, value, n )` and `array_move( from, to, n )` are one
  inline template each instead of the `long int` / `double` overloads.
  The value type comes from the array, so `array_set( ddum, 0, n )`
  still fills a `double` array with `0.`; mixing array types in
  `array_move` does not compile.
