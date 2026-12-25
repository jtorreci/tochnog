# post_calcul_materi_stress_force_reference_point

Gives one reference point per element group that fixes the thickness direction of the section.

**Status:** complete

## Description

`post_calcul_materi_stress_force_reference_point` belongs to the section force
calculation of `post_calcul -materi_stress -force`; see
[post_calcul_materi_stress_force](post_calcul_materi_stress_force.md).

For every element of a target group the reference point of that group defines
the thickness direction of the structure: the vector from the centroid of the
element toward the reference point. The two end faces of the section are the two
sides of the element whose outward normal is most perpendicular to that vector,
and the plot direction of the vectors is oriented toward the reference point.

A point at a large perpendicular distance from the structure works well: for a
sheet pile a point far away on the thickness line of the wall, for a tunnel a
point near the middle of the tunnel. The reference point also resolves a square
end face in 3D, whose two in-face edge lengths are equal and leave no shortest
direction.

One point is needed per element group, in the order of
[post_calcul_materi_stress_force_element_group](post_calcul_materi_stress_force_element_group.md):
`ndim` values per point, two in 2D and three in 3D. In 3D the record is
mandatory; in 2D the record is optional and the default point (0, 0) is used with
a warning. The checks are in `post_calcul_materi_stress_force_validate()` and the
direction is built in `msf_element_contribution_2d()` and
`msf_element_contribution_3d()` in `calcul_force.cc`.

## Syntax

```
post_calcul_materi_stress_force_reference_point <x_0> <y_0> [<z_0>] <x_1> <y_1> [<z_1>] ...
```

## Parameters

| Parameter | Meaning |
| --- | --- |
| `x_i`, `y_i`, `z_i` | Coordinates of the reference point of the i-th element group; `ndim` values per group. |

## Example

The 2 x 1 strip of two `-quad4` elements of
[post_calcul_materi_stress_force](post_calcul_materi_stress_force.md), with the
reference point far above the strip so that the thickness direction is the y
direction:

```tochnog
echo -no
number_of_space_dimensions 2
materi_velocity
materi_displacement
materi_stress
end_initia
node 1 0 0
node 2 1 0
node 3 2 0
node 4 0 1
node 5 1 1
node 6 2 1
element 1 -quad4 1 2 4 5
element 2 -quad4 2 3 5 6
group_type 0 -materi
group_materi_elasti_young 0 1000
group_materi_elasti_poisson 0 0.3
group_materi_membrane 0 -yes
group_materi_memory 0 -total_linear
bounda_dof 1 1 4 -velx -vely
bounda_time 1 0 0 1 0
bounda_dof 2 3 6 -vely
bounda_time 2 0 -0.001 1 -0.001
bounda_dof 3 3 6 -velx
bounda_time 3 0 0 1 0
post_calcul_materi_stress_force_element_group 0
post_calcul_materi_stress_force_reference_point 1. 1000.
post_calcul -materi_stress -force
control_timestep 1 1 1
control_print_materi_stress_force 100 -all
end_data
```

The two end faces of each element are the vertical sides, so the shear force
`shes_sig` is 0.1082 at every node and the moment `moms_sig` is -0.1082 at the
clamped left edge and +0.1082 at the right edge.

## Notes

- The number of values must be exactly the number of element groups times the
  number of space dimensions; any other length stops the run with an error that
  gives the expected and the given count.
- In 3D the record may not be left out; the run stops with an error. In 2D its
  absence prints a warning and the default point (0, 0) is used.
- The centroid of an element is the mean of its four corners in 2D and of its
  eight corners in 3D.
- When the reference point of a group coincides with the centroid of an element,
  that element contributes nothing and a warning is printed.
- When the selected thickness edge of an end face has no component along the line
  from the centroid toward the reference point, the plot direction cannot be
  oriented: a warning is printed and the geometric edge direction is kept.

## Differences with the Professional version

No known differences.

## See also

- [post_calcul_materi_stress_force](post_calcul_materi_stress_force.md)
- [post_calcul_materi_stress_force_element_group](post_calcul_materi_stress_force_element_group.md)
- [post_calcul_materi_stress_force_outer](post_calcul_materi_stress_force_outer.md)
- [post_calcul_materi_stress_force_plot_switch](post_calcul_materi_stress_force_plot_switch.md)
- [post_calcul_materi_stress_force_thickness_switch](post_calcul_materi_stress_force_thickness_switch.md)
