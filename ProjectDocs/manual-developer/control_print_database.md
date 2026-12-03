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
  `-yes` keeps `<base><icontrol>.dbs`. Any other value still writes
  `tn.tmp`.
- `database.cc`: `CONTROL_PRINT_DATABASE` INTEGER, length 1 (any word
  is accepted).

## Verification

Professional 02-08-2026 probes (C146, 2026-12-03): two indices 0 and 12
with two steps each: `-separate_index` -> `x_0.dbs` (time 1), `x_12.dbs`
(time 2); `-separate_sequential` -> `x_0000.dbs` .. `x_0003.dbs` (times
0.5 1 1.5 2); manual 6.265 "input_file_name_6.dbs". `-yes` is an input
error in the Professional. Tests `control_print_database_separate_index1`
and `control_print_database_separate_sequential1` (build_safe `pv_case`:
file names, `time_current`, `node_dof` present, no `tn.tmp`).

## Pending refactorings

- `print_database()` decides the file name and the contents from one
  `data_number` argument (`-yes`, `-everything`, `-size_tot`, a record
  number, ...); a separate file-name argument would be clearer.
- The other values still go to `tn.tmp` silently instead of an input
  error.
