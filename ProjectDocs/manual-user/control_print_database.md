# control_print_database

## Description

`control_print_database index switch` (Professional manual 6.265) prints
the complete database, the full status of the calculation, while the
control index `index` runs. Useful to inspect a calculation at chosen
moments, or to restart it from a printed state.

## Usage

```
control_print_database 6  -separate_index
```

## Parameters

| Switch | File |
|--------|------|
| `-separate_index` | `<input file name>_<index>.dbs` (`_6.dbs` above). The file is written at every time step of the index, so it holds the state at the end of the index. |
| `-separate_sequential` | `<input file name>_0000.dbs`, `_0001.dbs`, ...: one file per print, numbered with a counter of 4 digits shared by every index. |
| `-yes` | `<input file name><index>.dbs` (GNU extension, see below). |
| `-restart` | the restart file (`print_restart`; GNU extension, see below). |
| `-no` | nothing. |

Any other word stops the calculation with `Error detected for data item :
control_print_database` (test `control_print_database_value_error1`).

The complete database is also printed at the end of the calculation in
`<input file name>.dbs`. `control_print_database_method` selects the
contents (`-all`, `-size_tot`, `-size_tot_large`).

## Example

```
control_timestep 0  0.5 1.
control_timestep 12  0.5 1.
control_print_database 0  -separate_sequential
control_print_database 12  -separate_sequential
```

writes `<base>_0000.dbs` .. `<base>_0003.dbs` at the times 0.5, 1, 1.5
and 2 (test `control_print_database_separate_sequential1`; the
`-separate_index` variant is `control_print_database_separate_index1`,
which writes `<base>_0.dbs` and `<base>_12.dbs`).

## History

- C146 (2026-12-03): `-separate_index` and `-separate_sequential` write
  the files of the Professional 02-08-2026. Before, they wrote the
  database to `tn.tmp` without an error.
- C167 (2026-12-08): `-no` prints nothing and the other words are an
  input error, as in the Professional 02-08-2026. Before, `-no`, `-node`,
  ... wrote the database to `tn.tmp` and `-everything` wrote
  `<base><index>.dbs`. Tests `control_print_database_no1`,
  `control_print_database_value_error1`.

## Differences with the Professional version

- `-yes` writes `<input file name><index>.dbs` (no underscore); the
  Professional 02-08-2026 stops with `Error detected for data item :
  control_print_database` (class C row PRINT-DATABASE-YES).
- `-restart` writes the restart file; the Professional 02-08-2026 does not
  know the word (`I do not know : -restart`, class C row
  PRINT-DATABASE-RESTART).
