# control_print_database

## Files and functions

- `top.cc` (print block of the step): `control_print_database` at the
  current control index calls `print_restart()` for `-restart`, else
  `print_database( icontrol, VERSION_NORMAL, switch )`.
- `print_db.cc` `print_database()`: `-separate_index` and
  `-separate_sequential` are mapped onto the `-yes` contents (external
  records, initialisation part, filter of `control_print_filter`) and
  only change the file name: `snprintf( "%s_%ld.dbs", data_file_base,
  icontrol )`, or `"%s_%04ld.dbs"` with the static counter
  `dbs_sequential` (one increment per print, shared by every index).
  `-yes` keeps `<base><icontrol>.dbs`.
- `top.cc` dispatch (C167, 2026-12-08): `-no` prints nothing; `-restart`
  calls `print_restart()`; `-yes`, `-separate_index`,
  `-separate_sequential` call `print_database()`; any other value calls
  `db_error( CONTROL_PRINT_DATABASE, icontrol )` (Professional message
  "Error detected for data item : control_print_database"). Before, the
  other values reached `print_database()` and wrote `tn.tmp`
  (`-everything`: `<base><icontrol>.dbs`). The check runs when the index
  prints, not at input time as in the Professional.
- `database.cc`: `CONTROL_PRINT_DATABASE` INTEGER, length 1 (any word
  is accepted).
- Integer values (C218, 2026-12-21): `print_database()` writes a negative
  integer as `-<db_name(value)>` only when `db_name_known(value)` (a data
  item or dof name, or an input calcul name, `database.cc`); any other
  value is written as a number. `node_node` (printed with
  `control_print_database_method -all`) stores an indirect neighbour as
  `-node`; before, a node number past the name table (`MDAT`) read past
  `name[]` (garbage text that changed between runs, or a segmentation
  fault for nodes above 100000). `db_name()` returns an empty name past
  the table. A negative node number that is below `MDAT` still prints as
  the name with that code (for example node 3 as `-plus`): the printer
  cannot tell a code from a node number. The Professional does not print
  `node_node`. Tests `node_node_print_high_numbers1`, `db_api_test`.

## Verification

Professional 02-08-2026 probes (C146, 2026-12-03): two indices 0 and 12
with two steps each: `-separate_index` -> `x_0.dbs` (time 1), `x_12.dbs`
(time 2); `-separate_sequential` -> `x_0000.dbs` .. `x_0003.dbs` (times
0.5 1 1.5 2); manual 6.265 "input_file_name_6.dbs". `-yes` is an input
error in the Professional. C167 probes (2026-12-08): `-no` writes only
`<base>.dbs`; `-everything`, `-yes`, `-node` stop with "Error detected for
data item : control_print_database"; `-restart`, `-foo`, `-sigxx` are
unknown words. Tests `control_print_database_separate_index1`
and `control_print_database_separate_sequential1` (build_safe `pv_case`:
file names, `time_current`, `node_dof` present, no `tn.tmp`).

## Pending refactorings

- Records whose integers are never codes (`node_node`, `node_element`)
  could be flagged in `database.cc` so their negative values always print
  as numbers (C218 left the in-range names as they were).
- `print_database()` decides the file name and the contents from one
  `data_number` argument (`-yes`, `-everything`, `-size_tot`, a record
  number, ...); a separate file-name argument would be clearer.
- The value check could move to the input check (`check.cc`), so an
  index that never runs is also rejected, as in the Professional.
