# element_beam_direction

The local axes of a beam element, written as an output record after the calculation.

**Status:** complete

## Description

A beam element has its own local coordinate system: the local x axis runs along the beam, from the first node to the second one, and the local y and z axes complete a right-handed frame. The record `element_beam_direction` stores that frame, so that a post-processor can transform global results into the frame of the beam.

The record is written by the `beam()` and `beam_local()` routines of `beam.cc`. The `beam_local()` routine builds the frame from the beam direction and from the local z direction of the beam; the classic `beam()` routine writes the planar frame of a two-dimensional beam. The record is an output only: giving it in the input file has no effect.

The local z direction of a beam element comes from the first of the records that applies: `element_beam_direction_z` for that element, `group_beam_direction_z` for its group, `group_beam_direction_z_reference_point` for its group. Without any of them, a three-dimensional beam takes the global z axis as its local z, or the global y axis when the beam itself runs along z. See [group_beam_direction_z](group_beam_direction_z.md).

## Syntax

```
element_beam_direction <element> x_x x_y x_z y_x y_y y_z z_x z_y z_z
```

## Parameters

| Parameter | Meaning |
|---|---|
| `element` | Number of the beam element. |
| `x_x x_y x_z` | The local x axis, in global coordinates. |
| `y_x y_y y_z` | The local y axis, in global coordinates. |
| `z_x z_y z_z` | The local z axis, in global coordinates. |

All nine values are written by the program. The three axes are unit vectors, and each row of the matrix is one axis, as the `R` matrix of `beam_local()` in `beam.cc` shows.

## Example

A three-dimensional cantilever of length 1 along x, with a tip moment of 10 about z:

```tochnog
echo -no
number_of_space_dimensions 3
materi_velocity
materi_displacement
beam_rotation
end_initia
node 1 0 0 0
node 2 1 0 0
element 1 -beam 1 2
group_type 0 -beam
group_beam_young 0 1
group_beam_shear 0 1
group_beam_inertia 0 1 4 1
group_beam_memory 0 -total_linear
bounda_dof 0 1 -velx -vely -velz -rotx -roty -rotz
bounda_dof 2 2 -velx
bounda_force 1 2 -rotz
bounda_time 1 10.
control_timestep 0 1. 1.
end_data
```

The database file of the run holds the record of the element, with the local x axis along the global x axis, the local y axis along the global y axis and the local z axis along the global z axis:

```
element_beam_direction  1  1 0 0 0 1 0 0 0 1
```

## Notes

- The local y axis is the cross product of the local z axis and the local x axis, so the frame is right-handed.
- The local z direction is projected perpendicular to the beam axis before it is normalised; a direction record that is not perpendicular to the beam stops the run with an error.
- For a two-dimensional beam the record holds the planar frame, with the local z axis equal to the global z axis.

## Differences with the Professional version

- The two-dimensional beam has no Professional counterpart: the Professional binary of the reference version stops with a singular matrix on the two-dimensional beam probes. The GNU writes the same nine values as for the three-dimensional beam.
- The number of values is not a difference: the GNU writes nine values, as the Professional does. An earlier GNU layout with only the two in-plane values of the planar beam was removed; that row no longer exists in `ProjectDocs/DIVERGENCES-PROFESSIONAL.md`.

## See also

- [element_beam_force_moment](element_beam_force_moment.md)
- [group_beam_direction_z](group_beam_direction_z.md)
