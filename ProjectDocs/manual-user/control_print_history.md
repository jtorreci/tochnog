# control_print_history

`control_print_history` appends selected database values at each step to time history files.

**Status:** complete

## Description
For a control index the record selects database items whose values are written as a time series. At each step close of that index one line with the current time and the value is appended to one file per selected item. Use it to follow a displacement, a velocity, a stress component, a point value or any other active record over time.

A list entry is a triple `-<record> <index> <item>`: the record name, the record index and the item. A negative item is a dof label such as `-disy` and is written under its dof name; a nonnegative item is a zero-based position in the record.

The raw history files are affected by three companion records: [control_print_history_factor](control_print_history_factor.md) multiplies the values (default 1), [control_print_history_relative_time](control_print_history_relative_time.md) shifts the time axis (default 0), and [control_print_history_smooth](control_print_history_smooth.md) writes moving-average copies with a `smooth_` prefix. An item whose record is not active at its index writes nothing. The history is not gated by the `control_print_frequency_*` records.

## Syntax
```
control_print_history  <index>  -<record_0> <record_index_0> <item_0>  -<record_1> <record_index_1> <item_1> ...
```
`<index>` is the control index whose steps drive the history. Each triple starts with a negative record keyword, followed by an integer record index and an integer item.

## Parameters
| Parameter | Meaning |
| --- | --- |
| `index` | Integer control index of the history record. |
| `-<record>` | Data record keyword, for example `-node_dof`, `-node`, `-time_current`, `-element`, `-post_point_dof`. |
| `<record_index>` | Integer index of the record to read. The record must be active at that index at the step, otherwise the triple writes nothing. |
| `<item>` | Negative dof label (`-disy`, `-velx`, `-sigyy`, ...) or nonnegative zero-based item position in the record. A position outside the record stops the run with an error. |

## Example
The model is a one-dimensional `-bar2` element with a velocity prescribed at node 2 from t = 0.1. The record writes two files, `node_dof_2_velx.his` and `time_current.his`, each with two lines (t = 0.1 and t = 0.2).
```tochnog
echo -no
number_of_space_dimensions 1
materi_velocity
materi_displacement
materi_stress
end_initia
node 1 0
node 2 1
element 1 -bar2 1 2
group_type 0 -materi
group_materi_elasti_young 0 1
group_materi_memory 0 -total
bounda_dof 1 1 -velx
bounda_dof 2 2 -velx
bounda_time 2 0 0.1 100 0.1
control_timestep 20 0.1 0.2
control_print_history 20 -node_dof 2 -velx -time_current 0 0
end_data
```

## Output
One file per triple, named `<record>[_<index>][_<item>].his`. The index is left out for a record without index, and the item is left out for a record of length 1:

- `-node_dof 4 -disy` writes `node_dof_4_disy.his`.
- `-post_point_dof 0 -sigyy` writes `post_point_dof_0_sigyy.his`.
- `-node 2 0` writes `node_2_0.his`; in a one-dimensional model the node record has length 1 and the name is `node_2.his`.
- `-element_group 1 0` writes `element_group_1.his`.
- `-time_current 0 0` writes `time_current.his`.

Each line is `<time> <value>` in `%.12e`, for example `1.000000000000e-01 2.000000000000e+02`. Integer records are written as real numbers. Files are opened in append mode, also across runs, so remove old `.his` files before a new run.

## Notes
Record metadata is defined in `db_records.cc` `db_records_initialize()`: `control_print_history` is an `INTEGER` variable-length list of `DATA_ITEM_SIZE` values of class `CONTROL`. `top.cc` calls `print_hi.cc` `print_history()` at the step close of an active core control index, passing the triple list; the call is not inside the print-frequency gate. History is skipped for a step marked `step_history_skip` by automatic time stepping.

`print_hi.cc` `print_history()` reads the triples, resolves a negative dof label through the `DOF_LABEL` table generated in `db_records.cc` `db_records_initialize()`, checks the item position with `db_error()`, applies the relative time and the factor, and appends each line with `print_history_line()`. `print_hi.cc` `print_history_filename()` builds the file name. `print_hi.cc` `print_history_smooth()` is called from `top.cc` when `control_print_history_smooth` is active at the same index.

## Differences with the Professional version
None known.

## See also
[control_print_history_factor](control_print_history_factor.md), [control_print_history_relative_time](control_print_history_relative_time.md), [control_print_history_smooth](control_print_history_smooth.md)

## History
Implemented in the GNU series; file names and the `%.12e` line format were aligned with the reference on 2026-11-25 (C90).
