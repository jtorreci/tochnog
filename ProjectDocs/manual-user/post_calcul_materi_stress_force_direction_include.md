# post_calcul_materi_stress_force_direction_include

Neglects the element faces whose normal is perpendicular to a given direction in a 3D section force calculation.

**Status:** complete

## Description

`post_calcul_materi_stress_force_direction_include` is one of the two direction
records of the 3D section force calculation of
`post_calcul -materi_stress -force`; see
[post_calcul_materi_stress_force](post_calcul_materi_stress_force.md).

The direction is the height direction of a structure, for example the height of a
sheet pile. Every face of an element whose outward normal is perpendicular to
that direction is neglected, so the long side faces do not take part in the
section and the two faces with a normal along the direction remain: they are the
two end faces of the section. This is the complement of
[post_calcul_materi_stress_force_direction_exclude](post_calcul_materi_stress_force_direction_exclude.md),
which neglects the faces with a normal along the direction.

In 3D either this record or
[post_calcul_materi_stress_force_direction_exclude](post_calcul_materi_stress_force_direction_exclude.md)
is required; the two are mutually exclusive. The check is in
`post_calcul_materi_stress_force_validate()` and the face selection in
`msf_element_contribution_3d()`, both in `calcul_force.cc`.

In a 2D model the record is a 3D concept: a warning is printed and the record is
ignored. Its length is still checked.

## Syntax

```
post_calcul_materi_stress_force_direction_include <dir_x> <dir_y> <dir_z>
```

The record holds one direction; the vector is normalized by the calculation, so
its length does not matter.

## Parameters

| Parameter | Meaning |
| --- | --- |
| `dir_x`, `dir_y`, `dir_z` | Direction whose perpendicular faces are neglected; one value per space dimension. A face is neglected when the absolute value of the dot product of its unit normal with this direction is smaller than `eps`. |

## Example

One `-hex8` element of a plate with thickness 0.2 in y, length 1 in z and one
element in x. The direction is z; the faces with a normal perpendicular to z are
neglected, so the end faces of the section are the faces at z = 0 and z = 1:

```tochnog
echo -no
number_of_space_dimensions 3
materi_velocity
materi_displacement
materi_stress
end_initia
node 1 0 0 0
node 2 1 0 0
node 3 0 0.2 0
node 4 1 0.2 0
node 5 0 0 1
node 6 1 0 1
node 7 0 0.2 1
node 8 1 0.2 1
element 1 -hex8 1 2 3 4 5 6 7 8
group_type 0 -materi
group_materi_elasti_young 0 1000
group_materi_elasti_poisson 0 0.3
group_materi_memory 0 -total_linear
bounda_dof 1 1 3 5 7 -velx -vely -velz
bounda_time 1 0 0 1 0
bounda_dof 2 2 4 6 8 -vely
bounda_time 2 0 -0.001 1 -0.001
post_calcul_materi_stress_force_element_group 0
post_calcul_materi_stress_force_reference_point 0.5 1000. 0.5
post_calcul_materi_stress_force_direction_include 0. 0. 1.
post_calcul -materi_stress -force
control_timestep 1 1 1
control_print_materi_stress_force 100 -all
end_data
```

In `materi_stress_force.100` the thickness direction is y, the normal force is
nearly 0 and the bending moment `mom1y_sig` is -0.000143 at the nodes of the two
end faces at z = 0 and z = 1.

## Notes

- The length of the record must be equal to the number of space dimensions;
  otherwise the run stops with a data error for
  `post_calcul_materi_stress_force_direction_include`.
- Exactly four faces of each element must have a normal perpendicular to the
  direction, which is the case for a well-shaped section element with four long
  faces and two end caps. An element that does not satisfy this is skipped with a
  warning.
- The tolerance `eps` of the test is
  [post_calcul_materi_stress_force_direction_include_epsilon](post_calcul_materi_stress_force_direction_include_epsilon.md),
  default `1.e-8`.
- This record and
  [post_calcul_materi_stress_force_direction_exclude](post_calcul_materi_stress_force_direction_exclude.md)
  may not both be given; both together stop the run with an error.
- In a 2D model a warning is printed and the record is ignored, but its length is
  still checked against the number of space dimensions.

## Differences with the Professional version

No known differences.

## See also

- [post_calcul_materi_stress_force](post_calcul_materi_stress_force.md)
- [post_calcul_materi_stress_force_direction_include_epsilon](post_calcul_materi_stress_force_direction_include_epsilon.md)
- [post_calcul_materi_stress_force_direction_exclude](post_calcul_materi_stress_force_direction_exclude.md)
- [post_calcul_materi_stress_force_reference_point](post_calcul_materi_stress_force_reference_point.md)
