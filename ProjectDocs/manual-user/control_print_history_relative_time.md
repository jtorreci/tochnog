# control_print_history_relative_time

`control_print_history_relative_time` subtracts a fixed time from the first column of the history files of its control index.

**Status:** complete

## Description
The time written in the history files of an index is `time_current - tr` instead of the actual time. This is useful when a sudden event happens after a long initial stage: the long initial time is removed from the time axis of the history plot. The values are not changed.

The record belongs to the same control index as the `control_print_history` record it modifies. The raw files and the smoothed `smooth_` files share the shifted time axis. Without the record the subtracted time is 0, so the actual time is written.

## Syntax
```
control_print_history_relative_time  <index>  <tr>
```
`<index>` is the control index of the `control_print_history` record. `<tr>` is the time to subtract, in the time units of the calculation.

## Parameters
| Parameter | Meaning |
| --- | --- |
| `index` | Integer control index of the matching `control_print_history` record. |
| `tr` | Real relative time subtracted from the printed time. Default `0`. |

## Example
Two control blocks write the displacement `disx` of a one-dimensional bar. Block 20 runs from t = 0.1 to 0.3 with `tr = 0.2`; its file `node_dof_1_disx.his` ends at time 0.1 (0.3 - 0.2). Block 21 has no relative-time record.
```tochnog
echo -no
number_of_space_dimensions 1
materi_velocity
materi_displacement
materi_strain_total
materi_stress
end_initia

bounda_force  2  2 -velx
bounda_time  1  0 0 100 0
bounda_time  2  0 0.1 100 0.1
bounda_unknown  1  1 -velx
control_print_history  20  -node_dof 1 -disx
control_print_history  21  -node_dof 2 -disx
control_print_history_relative_time  20  0.2
control_timestep  20  0.1 0.3
control_timestep  21  0.1 0.1
element  1  -bar2 1 2
geometry_line  1  0 1 0.0001
group_materi_elasti_young  0  1
group_materi_memory  0  -total
group_truss_area  1  1
group_truss_memory  1  -updated_without_rotation
group_truss_young  1  1
group_type  0  -materi
group_type  1  -truss
node  1  0
node  2  1
options_mesh   -fixed_in_space
options_processors   1
options_stabilization   -static
target_item  0  -node_dof 2 -disx
target_value  0  0.1 0.01
node_dof  1  0 0 0 0 0 0 0 0 0 0 0 0 0 0
node_dof  2  0 0 0 0 0 0 0 0 0 0 0 0 0 0
end_data
```

## Output
The files and columns are those of [control_print_history](control_print_history.md). Only the first column changes, by `- tr`; files with the `smooth_` prefix use the same shifted time.

## Notes
Record metadata is defined in `db_records.cc` `db_records_initialize()`: `control_print_history_relative_time` is a `DOUBLE_PRECISION` single value, class `CONTROL`, with `data_required` set to `CONTROL_PRINT_HISTORY`.

Both `print_hi.cc` `print_history()` and `print_hi.cc` `print_history_smooth()` read the record with `db_get_if_exists( CONTROL_PRINT_HISTORY_RELATIVE_TIME, icontrol, &time_relative, ldum )`, starting from `time_relative = 0.`, and subtract it from `TIME_CURRENT` before writing.

## Differences with the Professional version
None known.

## See also
[control_print_history](control_print_history.md), [control_print_history_factor](control_print_history_factor.md), [control_print_history_smooth](control_print_history_smooth.md)

## History
Implemented 2026-08-26 (Sprint 11).
