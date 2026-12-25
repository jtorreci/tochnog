# control_print_beam_force_moment_coordinates

`control_print_beam_force_moment_coordinates` defines the cut segment used for beam force and moment output.

**Status:** complete

## Description
Supply the start and end points of one straight segment in model coordinates. In 2D give two coordinates per point; in 3D give three. The parent print record selects beam-family elements whose axes intersect this segment.

## Syntax
```
control_print_beam_force_moment_coordinates <control_index> <x0> <y0> [<z0>] <x1> <y1> [<z1>]
```

## Parameters
| Parameter | Meaning |
|---|---|
| `control_index` | Integer control index of the parent `control_print_beam_force_moment`. |
| `x0 y0 [z0]` | Real coordinates of the segment start, in model length units. |
| `x1 y1 [z1]` | Real coordinates of the segment end, in model length units. |

## Example
The example cuts the 2D beam at `x = 0.25`; inspect `beam_force_moment.5`.
```tochnog
echo -no
number_of_space_dimensions 2
materi_velocity
materi_velocity_integrated
beam_rotation
end_initia

bounda_force  1  2 -vely
bounda_time  0  0 0 100 0
bounda_time  1  0 0.01 100 0.01
bounda_time  2  0 0 100 0
bounda_unknown  0  1 -velx -vely -rotz
bounda_unknown  2  2 -velx
control_print_beam_force_moment  5  -separate_index
control_print_beam_force_moment_coordinates  5  0.25 -0.5 0.25 0.5
control_timestep  5  0.1 0.1
element  1  -beam 1 2
group_beam_young  0  1
group_beam_inertia  0  1
group_type  0  -beam
node  1  0 0
node  2  1 0
options_convection   -no
options_mesh   -fixed_in_space -fixed_in_space
options_processors   1
options_stabilization   -static
node_dof  1  0 0 0 0 0
node_dof  2  0 0 0 0 0
end_data
```

## Notes
Exactly `2*ndim` values are required. The two points must not coincide. There is no default segment.

Record metadata is defined in `db_records.cc` `db_records_initialize()`. The values are read and validated in `print_beam_force_moment.cc` `print_beam_force_moment()`.

## Differences with the Professional version
The intersection and zero-suppression conventions are tracked as [PRINT-DECISIONS](../DIVERGENCES-PROFESSIONAL.md).

## See also
[control_print_beam_force_moment](control_print_beam_force_moment.md)
