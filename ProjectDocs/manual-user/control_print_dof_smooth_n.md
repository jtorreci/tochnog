# control_print_dof_smooth_n

`control_print_dof_smooth_n` sets the number of smoothing passes for `control_print_dof` output.

**Status:** complete

## Description
The passes are applied to the components selected by `control_print_dof_smooth_dof`. The default is 10 passes.

## Syntax
```
control_print_dof_smooth_n <control_index> <passes>
```

## Parameters
| Parameter | Meaning |
|---|---|
| `control_index` | Integer control index of the parent smoothing record. |
| `passes` | Integer `n >= 1`. Default 10. Values below 1 are an error. |

## Example
At control index 70 three smoothing passes are applied to `velx`; index 71 uses the default.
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
control_print_dof  70  -separate_index
control_print_dof  71  -separate_index
control_print_dof_id  70  -no
control_print_dof_id  71  -no
control_print_dof_smooth_dof  70  -velx
control_print_dof_smooth_dof  71  -velx
control_print_dof_smooth_n  70  3
control_timestep  70  1 1
control_timestep  71  1 1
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

## Notes
Record metadata is defined in `db_records.cc` `db_records_initialize()`. The count is read in `print_hi.cc` `print_dof_smooth_apply()`.

## Differences with the Professional version
None known.

## See also
[control_print_dof_smooth_dof](control_print_dof_smooth_dof.md)
