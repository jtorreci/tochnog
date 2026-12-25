# control_print_dof_smooth_dof

`control_print_dof_smooth_dof` selects dof components for smoothing in `control_print_dof` output.

**Status:** complete

## Description
Name dof labels to smooth, or use `-all` for every component. Each pass replaces a node value with the arithmetic mean of the other nodes in its adjacent elements. The smoothing affects the printed copy, not the calculation database. Without this record, no dof smoothing is applied.

## Syntax
```
control_print_dof_smooth_dof <control_index> <-all|dof_label> [dof_label ...]
```

## Parameters
| Parameter | Meaning |
|---|---|
| `control_index` | Integer control index of the parent `control_print_dof`. |
| `-all` | Smooth every printed dof component. |
| `dof_label` | A dof label such as `-velx`. Unmatched labels are ignored. |

## Example
The example smooths every dof component once at control index 60; index 61 is unsmoothed.
```tochnog
echo -no
number_of_space_dimensions 1
materi_velocity
end_initia

bounda_time  0  0 0 100 0
bounda_time  1  0 1 100 1
bounda_time  2  0 2 100 2
bounda_time  3  0 3 100 3
bounda_time  4  0 4 100 4
bounda_unknown  0  1 -velx
bounda_unknown  1  2 -velx
bounda_unknown  2  3 -velx
bounda_unknown  3  4 -velx
bounda_unknown  4  5 -velx
control_print_dof  60  -separate_index
control_print_dof  61  -separate_index
control_print_dof_id  60  -no
control_print_dof_id  61  -no
control_print_dof_smooth_dof  60  -all
control_print_dof_smooth_n  60  1
control_timestep  60  1 1
control_timestep  61  1 1
element  1  -bar2 1 2
element  2  -bar2 2 3
element  3  -bar2 3 4
element  4  -bar2 4 5
node  1  0
node  2  1
node  3  2
node  4  3
node  5  4
options_convection   -no
options_inertia   -no
options_mesh   -fixed_in_space
options_processors   1
options_stabilization   -static
node_dof  1  0
node_dof  2  0
node_dof  3  0
node_dof  4  0
node_dof  5  0
end_data
```

## Output
The selected components in the ordinary `control_print_dof` files contain smoothed values. Coordinates and the optional original-node-number column are not smoothed.

## Notes
A node without element neighbours keeps its value. Smoothing runs only when the parent `control_print_dof` call is allowed.

Record metadata is defined in `db_records.cc` `db_records_initialize()`. Selection and smoothing are implemented in `print_hi.cc` `print_dof()` and `print_dof_smooth_apply()`.

## Differences with the Professional version
None known.

## See also
[control_print_dof](control_print_dof.md)
[control_print_dof_smooth_n](control_print_dof_smooth_n.md)
