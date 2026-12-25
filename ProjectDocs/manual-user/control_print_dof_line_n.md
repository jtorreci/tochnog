# control_print_dof_line_n

`control_print_dof_line_n` sets the number of sample points on a dof-output polyline.

**Status:** complete

## Description
Points are equally spaced by arc length over the complete polyline, including both endpoints when more than one point is requested. The default is 5.

## Syntax
```
control_print_dof_line_n <control_index> <number_of_points>
```

## Parameters
| Parameter | Meaning |
|---|---|
| `control_index` | Integer control index of the parent `control_print_dof_line`. |
| `number_of_points` | Integer `n >= 1`. Default 5. `n = 1` samples the first vertex. |

## Example
The example writes three samples at control index 31 and five at index 32.
```tochnog
echo -no
number_of_space_dimensions 2
materi_velocity
materi_displacement
materi_stress
end_initia

bounda_time  0  0 0 100 0
bounda_time  1  0 0 100 0
bounda_time  2  0 -0.01 100 -0.01
bounda_unknown  0  -ra 1 2 -ra -vely
bounda_unknown  1  -ra 1 2 -ra -velx
bounda_unknown  2  -ra 3 4 -ra -vely
control_print_dof_line  31  -separate_index
control_print_dof_line  32  -separate_index
control_print_dof_line_coordinates  31  0.5 0 0.5 1
control_print_dof_line_coordinates  32  0.5 0 0.5 1
control_print_dof_line_n  31  3
control_print_dof_line_n  32  5
control_timestep  31  1 1
control_timestep  32  1 1
element  1  -quad4 1 2 3 4
element_group  1  0
group_materi_density  0  1
group_materi_elasti_poisson  0  0
group_materi_elasti_young  0  1000
group_materi_memory  0  -total
group_type  0  -materi
node  1  0 0
node  2  1 0
node  3  0 1
node  4  1 1
options_convection   -no
options_inertia   -no
options_mesh   -fixed_in_space -fixed_in_space
options_processors   1
options_stabilization   -static
node_dof  1  0 0 0 0 0 0 0 0 0 0
node_dof  2  0 0 0 0 0 0 0 0 0 0
node_dof  3  0 0 0 0 0 0 0 0 0 0
node_dof  4  0 0 0 0 0 0 0 0 0 0
end_data
```

## Notes
A value below 1 is an error.

Record metadata is defined in `db_records.cc` `db_records_initialize()`. The count is read in `print_dl.cc` `print_dof_line_point()`.

## Differences with the Professional version
The GNU output decisions and defaults are tracked as [PRINT-DECISIONS](../DIVERGENCES-PROFESSIONAL.md).

## See also
[control_print_dof_line](control_print_dof_line.md)
