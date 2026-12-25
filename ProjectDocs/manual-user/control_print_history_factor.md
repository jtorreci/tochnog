# control_print_history_factor

`control_print_history_factor` multiplies each value written by `control_print_history` at the same control index.

**Status:** complete

## Description
The record gives one real multiplication factor per history data item (per triple of the matching `control_print_history` record), in the same order. Use it to scale output units without changing the model input, for example to print a stress in kPa when the model uses Pa. Items without a factor keep the default factor 1.

For an integer source record the scaled value is truncated to an integer before it is written as a real number. The factors apply to the raw history files of `control_print_history`; the smoothed files of `control_print_history_smooth` are computed from the unscaled values.

## Syntax
```
control_print_history_factor  <index>  <factor_0> <factor_1> ...
```
`<index>` is the control index of the `control_print_history` record the factors belong to.

## Parameters
| Parameter | Meaning |
| --- | --- |
| `index` | Integer control index of the matching `control_print_history` record. |
| `factor_i` | Real multiplier for the i-th history triple. Default `1.0` for items without a factor; extra values are ignored. |

## Example
The one-dimensional model writes the velocity at node 2 and the integer value 1 of `-element 1 1`. `control_print_history_factor 20 1000. 1.` multiplies `node_dof_2_velx.his` by 1000 and leaves `element_1_1.his` at its integer value.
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
element_group 1 0
group_type 0 -materi
group_materi_elasti_young 0 1
group_materi_memory 0 -total
bounda_dof 1 1 -velx
bounda_dof 2 2 -velx
bounda_time 2 0 0.1 100 0.1
control_timestep 20 0.1 0.2
control_print_history 20 -node_dof 2 -velx -element 1 1
control_print_history_factor 20 1000. 1.
end_data
```

## Output
The files and line format are those of [control_print_history](control_print_history.md); only the value column is multiplied. With the example, the two lines of `node_dof_2_velx.his` hold the velocity scaled by 1000 and `element_1_1.his` holds the integer value 1.

## Notes
Record metadata is defined in `db_records.cc` `db_records_initialize()`: `control_print_history_factor` is a `DOUBLE_PRECISION` variable-length list of `DATA_ITEM_SIZE` values, class `CONTROL`, with `data_required` set to `CONTROL_PRINT_HISTORY`.

`print_hi.cc` `print_history()` reads the record with `db_get_vec_if_exists<double>( CONTROL_PRINT_HISTORY_FACTOR, icontrol )` and uses `factor = iset < factor_d.size() ? factor_d[iset] : 1.0`; for an `INTEGER` source record it writes `(double)(long int)(factor * value)`. `print_hi.cc` `print_history_smooth()` does not read the factor record.

## Differences with the Professional version
None known.

## See also
[control_print_history](control_print_history.md), [control_print_history_relative_time](control_print_history_relative_time.md), [control_print_history_smooth](control_print_history_smooth.md)

## History
Implemented 2026-08-04.
