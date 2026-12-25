# control_print_dof_line_element_group

`control_print_dof_line_element_group` restricts line interpolation to selected element groups.

**Status:** complete

## Description
List the integer element-group numbers whose elements may contain sample points. Without this record, all elements are searched. Samples not found in the selected groups are omitted from the output.

## Syntax
```
control_print_dof_line_element_group <control_index> <group_0> [<group_1> ...]
```

## Parameters
| Parameter | Meaning |
|---|---|
| `control_index` | Integer control index of the parent `control_print_dof_line`. |
| `group_i` | Integer element-group number to include in the point search. |

## Example
Control index 34 samples only group 1; index 35 uses the default search through all groups.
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
bounda_unknown  0  -ra 1 2 5 -ra -vely
bounda_unknown  1  -ra 1 2 5 -ra -velx
bounda_unknown  2  -ra 3 4 6 -ra -vely
control_print_dof_line  34  -separate_index
control_print_dof_line  35  -separate_index
control_print_dof_line_coordinates  34  0 0.5 2 0.5
control_print_dof_line_coordinates  35  0 0.5 2 0.5
control_print_dof_line_element_group  34  1
control_print_dof_line_n  34  3
control_print_dof_line_n  35  3
control_timestep  34  1 1
control_timestep  35  1 1
element  1  -quad4 1 2 3 4
element  2  -quad4 2 5 4 6
element_group  1  0
element_group  2  1
group_materi_density  0  1
group_materi_density  1  1
group_materi_elasti_poisson  0  0
group_materi_elasti_poisson  1  0
group_materi_elasti_young  0  1000
group_materi_elasti_young  1  1000
group_materi_memory  0  -total
group_materi_memory  1  -total
group_type  0  -materi
group_type  1  -materi
node  1  0 0
node  2  1 0
node  3  0 1
node  4  1 1
node  5  2 0
node  6  2 1
options_convection   -no
options_inertia   -no
options_mesh   -fixed_in_space -fixed_in_space
options_processors   1
options_stabilization   -static
node_dof  1  0 0 0 0 0 0 0 0 0 0
node_dof  2  0 0 0 0 0 0 0 0 0 0
node_dof  3  0 0 0 0 0 0 0 0 0 0
node_dof  4  0 0 0 0 0 0 0 0 0 0
node_dof  5  0 0 0 0 0 0 0 0 0 0
node_dof  6  0 0 0 0 0 0 0 0 0 0
end_data
```

## Notes
Record metadata is defined in `db_records.cc` `db_records_initialize()`. The group list is read by `print_dl.cc` `dof_line_interpolate()`.

## Differences with the Professional version
The GNU output decisions and defaults are tracked as [PRINT-DECISIONS](../DIVERGENCES-PROFESSIONAL.md).

## See also
[control_print_dof_line](control_print_dof_line.md)
