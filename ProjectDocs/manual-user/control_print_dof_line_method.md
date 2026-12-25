# control_print_dof_line_method

`control_print_dof_line_method` selects the nodal geometry used to locate and interpolate line samples.

**Status:** complete

## Description
`-node` uses the stored `node` coordinates. `-node_start_refined` uses `node_start_refined` where available and falls back to `node`; this is the default. The coordinates written to the output remain the requested polyline sample coordinates in both modes.

## Syntax
```
control_print_dof_line_method <control_index> <-node|-node_start_refined>
```

## Parameters
| Parameter | Meaning |
|---|---|
| `control_index` | Integer control index of the parent `control_print_dof_line`. |
| `-node` | Locate samples and evaluate shape functions with stored `node` coordinates. |
| `-node_start_refined` | Use `node_start_refined` with fallback to `node`. This is the default. |

## Example
The example prints once with each geometry method at control indices 38 and 39.
```tochnog
echo -no
number_of_space_dimensions 2
materi_velocity
materi_stress
end_initia

bounda_time  0  0 0 100 0
bounda_time  1  0 0 100 0
bounda_time  2  0 -0.01 100 -0.01
bounda_unknown  0  -ra 1 2 -ra -vely
bounda_unknown  1  -ra 1 4 -ra -velx
bounda_unknown  2  -ra 3 4 -ra -vely
control_print_dof_line  38  -separate_index
control_print_dof_line  39  -separate_index
control_print_dof_line_coordinates  38  0.5 0 0.5 0.995
control_print_dof_line_coordinates  39  0.5 0 0.5 0.995
control_print_dof_line_method  38  -node_start_refined
control_print_dof_line_method  39  -node
control_print_dof_line_n  38  2
control_print_dof_line_n  39  2
control_timestep  38  1 1
control_timestep  39  1 1
element  1  -quad4 1 2 3 4
element_group  1  0
group_materi_density  0  1
group_materi_elasti_poisson  0  0
group_materi_elasti_young  0  1000
group_materi_memory  0  -updated_without_rotation
group_type  0  -materi
node  1  0 0
node  2  1 0
node  3  0 1
node  4  1 1
node_start_refined  1  0 0
node_start_refined  2  1 0
node_start_refined  3  0 1
node_start_refined  4  1 1
options_convection   -no
options_inertia   -no
options_mesh   -follow_material -follow_material
options_processors   1
options_stabilization   -static
node_dof  1  0 0 0 0 0 0 0 0
node_dof  2  0 0 0 0 0 0 0 0
node_dof  3  0 0 0 0 0 0 0 0
node_dof  4  0 0 0 0 0 0 0 0
end_data
```

## Notes
`-node_deformed_mesh` is not accepted by this record. The point-output family does not read this option.

Record metadata is defined in `db_records.cc` `db_records_initialize()`. The method is read in `print_dl.cc` `print_dof_line_point()`.

## Differences with the Professional version
The GNU output decisions and defaults are tracked as [PRINT-DECISIONS](../DIVERGENCES-PROFESSIONAL.md).

## See also
[control_print_dof_line_node_type](control_print_dof_line_node_type.md)
[control_print_dof_line](control_print_dof_line.md)
