# control_print_dof_line_coordinates

`control_print_dof_line_coordinates` defines the vertices of the polyline sampled by `control_print_dof_line`.

**Status:** complete

## Description
List at least two points in model coordinates. Consecutive points define the polyline segments. Each point has `ndim` real coordinates.

## Syntax
```
control_print_dof_line_coordinates <control_index> <x0> <y0> [<z0>] <x1> <y1> [<z1>] [...]
```

## Parameters
| Parameter | Meaning |
|---|---|
| `control_index` | Integer control index of the parent `control_print_dof_line`. |
| `x y [z]` | Real vertex coordinates in model length units. Two or more vertices are required. |

## Example
The example defines a vertical segment from `(0.5, 0)` to `(0.5, 1)`.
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
control_print_dof_line  30  -separate_index
control_print_dof_line_coordinates  30  0.5 0 0.5 1
control_print_dof_line_n  30  3
control_timestep  30  1 1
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
The value count must be a multiple of `ndim` and at least `2*ndim`. There is no default polyline.

Record metadata is defined in `db_records.cc` `db_records_initialize()`. The coordinates are read and validated in `print_dl.cc` `print_dof_line_point()`.

## Differences with the Professional version
The GNU output decisions and defaults are tracked as [PRINT-DECISIONS](../DIVERGENCES-PROFESSIONAL.md).

## See also
[control_print_dof_line](control_print_dof_line.md)
