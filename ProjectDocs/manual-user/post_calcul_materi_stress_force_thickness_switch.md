# post_calcul_materi_stress_force_thickness_switch

Selects, per element group in 3D, whether the shortest or the longest edge of the end face is the thickness direction.

**Status:** complete

## Description

`post_calcul_materi_stress_force_thickness_switch` belongs to the 3D section
force calculation of `post_calcul -materi_stress -force`; see
[post_calcul_materi_stress_force](post_calcul_materi_stress_force.md).

An end face of a section element has two in-face edge directions: the thickness
direction of the structure and the length direction along the section. By default
the shorter of the two edges is the thickness direction, which is right for a
thin wall of which the thickness is much smaller than the element size along the
wall. With `-yes` the longer edge becomes the thickness direction, which is
needed for example in a tunnel shell whose elements are shorter in the tunnel
length direction than through the thickness.

There is one switch per element group, in the order of
[post_calcul_materi_stress_force_element_group](post_calcul_materi_stress_force_element_group.md).
The switch is read in `msf_calculate_node_3d()` and used in
`msf_element_contribution_3d()`, both in `calcul_force.cc`. In 2D it is checked
but not used, because a 2D section has only two sides and no in-face edge to
choose.

The switch also sets the length `l` of the section: the other edge of the face is
the length direction, and the section forces are given per unit length along it.

## Syntax

```
post_calcul_materi_stress_force_thickness_switch <switch_0> <switch_1> ...
```

## Parameters

| Parameter | Meaning |
| --- | --- |
| `switch_i` | `-no` (default): the shortest in-face edge is the thickness direction. `-yes`: the longest in-face edge is the thickness direction. |

## Example

One `-hex8` element with thickness 1 in y, one element in x and length 0.2 in z.
The faces normal to z are neglected, the end faces are at x = 0 and x = 1, and
the longer edge of these faces is the y edge, which is taken as the thickness
direction:

```tochnog
echo -no
number_of_space_dimensions 3
materi_velocity
materi_displacement
materi_stress
end_initia
node 1 0 0 0
node 2 1 0 0
node 3 0 1 0
node 4 1 1 0
node 5 0 0 0.2
node 6 1 0 0.2
node 7 0 1 0.2
node 8 1 1 0.2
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
post_calcul_materi_stress_force_reference_point 0.5 1000. 0.1
post_calcul_materi_stress_force_direction_exclude 0. 0. 1.
post_calcul_materi_stress_force_thickness_switch -yes
post_calcul -materi_stress -force
control_timestep 1 1 1
control_print_materi_stress_force 100 -all
end_data
```

In `materi_stress_force.100` the thickness direction is y, so the shear force is
0.2204 in `shey_sig` and in `shes_sig`, and the bending moment about the
thickness direction is -0.2204 in `mom1y_sig` and in `mom1s_sig`.

## Notes

- The number of switches must be equal to the number of element groups; another
  length stops the run with an error.
- Only the values `-yes` and `-no` are accepted for a switch; another value is a
  data error for `post_calcul_materi_stress_force_thickness_switch`.
- A face with two edges of equal length, which is a square section in 3D, has no
  shortest direction: the edge that is better aligned with the direction from the
  element centroid toward the reference point wins, and when both are equally
  aligned the first border edge is kept. For a square section, place the
  reference point on the thickness line and consider `-yes`.
- In 2D the record is accepted and checked, and has no effect.

## Differences with the Professional version

- A square end face in 3D without this switch set to `-yes`: the GNU breaks the
  tie with the reference point and produces a valid section frame, while the
  Professional binary produces a degenerate frame with zero vector components and
  the moment in the `mom2` slot. The default `-no` is the same in both. This is
  the row `C3` of
  [DIVERGENCES-PROFESSIONAL.md](../DIVERGENCES-PROFESSIONAL.md).

## See also

- [post_calcul_materi_stress_force](post_calcul_materi_stress_force.md)
- [post_calcul_materi_stress_force_element_group](post_calcul_materi_stress_force_element_group.md)
- [post_calcul_materi_stress_force_reference_point](post_calcul_materi_stress_force_reference_point.md)
- [post_calcul_materi_stress_force_direction_exclude](post_calcul_materi_stress_force_direction_exclude.md)
