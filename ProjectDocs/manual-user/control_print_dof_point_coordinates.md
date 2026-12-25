# control_print_dof_point_coordinates

`control_print_dof_point_coordinates` defines the point sampled by `control_print_dof_point`.

**Status:** complete

## Description
Give one point in model coordinates. The first `ndim` real values define its position. The point is located in the mesh and nodal values are interpolated there.

## Syntax
```
control_print_dof_point_coordinates <control_index> <x> <y> [<z>]
```

## Parameters
| Parameter | Meaning |
|---|---|
| `control_index` | Integer control index of the parent `control_print_dof_point`. |
| `x y [z]` | Real point coordinates in model length units. At least `ndim` values are required; values beyond `ndim` are ignored. |

## Example
The example samples the center of a unit square at `(0.5, 0.5)`.
```tochnog
echo -no
number_of_space_dimensions 2
materi_velocity
materi_displacement
materi_stress
end_initia

bounda_time  0  0 -0.01 100 -0.01
bounda_time  1  0 0 100 0
bounda_unknown  0  -ra 1 4 -ra -vely
bounda_unknown  1  -ra 1 4 -ra -velx
control_print_dof_point  44  -separate_index
control_print_dof_point_coordinates  44  0.5 0.5
control_timestep  44  0.1 0.2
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
post_calcul   -materi_displacement -average
node_dof  1  0 0 0 0 0 0 0 0 0 0
node_dof  2  0 0 0 0 0 0 0 0 0 0
node_dof  3  0 0 0 0 0 0 0 0 0 0
node_dof  4  0 0 0 0 0 0 0 0 0 0
end_data
```

## Notes
There is no default point. Fewer than `ndim` values are an error.

Record metadata is defined in `db_records.cc` `db_records_initialize()`. The coordinates are read in `print_dl.cc` `print_dof_line_point()`.

## Differences with the Professional version
Outside-mesh handling is a documented GNU decision tracked as [PRINT-DECISIONS](../DIVERGENCES-PROFESSIONAL.md).

## See also
[control_print_dof_point](control_print_dof_point.md)
