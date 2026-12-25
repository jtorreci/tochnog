# control_print_beam_force_moment

`control_print_beam_force_moment` writes local force and moment components for beam-family elements intersected by a cut segment.

**Status:** complete

## Description
Use this record to inspect internal resultants on a section through `-beam`, `-truss`, or `-trussbeam` elements. The cut endpoints are supplied by `control_print_beam_force_moment_coordinates`. Elements are ordered by their intersection distance from the cut start.

## Syntax
```
control_print_beam_force_moment <control_index> <-separate_index|-separate_sequential>
control_print_beam_force_moment_coordinates <control_index> <start_coordinates> <end_coordinates>
```

## Parameters
| Parameter | Meaning |
|---|---|
| `control_index` | Integer control index shared with the coordinates record. |
| `-separate_index` | Append to `beam_force_moment.<control_index>`. |
| `-separate_sequential` | Append to `beam_force_moment.<sequence>`, using a run-local counter. |

## Example
The vertical cut crosses the beam near its fixed end. Inspect `beam_force_moment.5`.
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

## Output
Each selected element contributes one line: distance, six force/moment components at the first node, then six at the second node. Components use the local element axes. No file is created when no element intersects the cut. Repeated prints append to the file.

## Notes
The coordinates record is mandatory and contains exactly `2*ndim` real values. A zero-length cut is an error. The selection tolerance is `1.e-6 * max(1, cut_length)`. Components smaller than `1.e-6 * (1 + max_abs_component)` are printed as zero.

Record metadata is defined in `db_records.cc` `db_records_initialize()`. Output is implemented in `print_beam_force_moment.cc` `print_beam_force_moment()`.

## Differences with the Professional version
The selection tolerance, zero suppression, append behavior, and beam-plane conventions are GNU decisions tracked as [PRINT-DECISIONS](../DIVERGENCES-PROFESSIONAL.md).

## See also
[control_print_beam_force_moment_coordinates](control_print_beam_force_moment_coordinates.md)
[control_print_beam_force_moment_switch](control_print_beam_force_moment_switch.md)
