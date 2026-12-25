# post_calcul_materi_stress_force

Calculates the section forces and moments per node of an isoparametric structure that is one element thick.

**Status:** complete

## Description

`post_calcul -materi_stress -force` gives the normal force, the shear force and
the bending moment of a structure that is modelled with one element over its
thickness, such as a sheet pile, a tunnel shell or a ring. The results are nodal
values, one set per node, written to `node_dof_calcul`; see
[post_calcul_materi_stress_force_sig_records](post_calcul_materi_stress_force_sig_records.md)
for the item names.

Two dimensions use `-quad4` and `-quad9` elements and give nine items per node:
normal force, shear force and moment. Three dimensions use `-hex8` and `-hex27`
elements and give sixteen items: normal force, shear force, moment 1 (the
moment of the normal force with the arm in the thickness direction) and moment
2 (with the arm in the length direction). All values are per unit length:
`l = 1` for a plane 2D model, `l = 2 * pi * radius` of the element centroid
for an axisymmetric model, and `l` equal to the element size in the length
direction for a 3D model.

The section resultants are the equilibrium statics of the loads. The routine
`msf_element_internal_forces_2d()` and `msf_element_internal_forces_3d()` in
`calcul_force.cc` build the internal forces of every element from its
integration-point stresses, `f_elem = integral of B_transposed * sigma dV`, with
the same quadrature rule that the element itself used. The resultant over an end
face is the sum of the internal forces of the nodes of that face. Because the
internal forces of a converged solution are in equilibrium with the applied
loads, the face resultant equals the applied-load resultant of the free body.
`msf_face_resultants_2d()` and `msf_face_resultants_3d()` reduce it to:

- the normal force `nor`, the component of the resultant along the outward
  normal of the face, positive for tension;
- the shear force `she`, the magnitude of the component of the resultant along
  the thickness direction of the face, always positive;
- the moment `mom` (2D), `mom1` and `mom2` (3D), the moment of the normal
  components of the internal forces about the middle of the face, with the
  thickness arm for `mom1` and the length arm for `mom2`.

The geometry is set by the configuration records. A reference point per element
group defines the thickness direction of the structure: the line from the
element centroid toward the reference point. The two end faces of an element are
the cross sections perpendicular to that direction; they are the sides whose
outward normal is most perpendicular to it. In 3D the direction records also take
part: they select which element faces are candidates for the section, see
[post_calcul_materi_stress_force_direction_exclude](post_calcul_materi_stress_force_direction_exclude.md)
and
[post_calcul_materi_stress_force_direction_include](post_calcul_materi_stress_force_direction_include.md).

The nodes of an end face receive the values of that face. The nodes of the plane
between the two end faces, which exist in `-quad9` and `-hex27` elements, receive
the mean of the two faces with
[post_calcul_materi_stress_force_average](post_calcul_materi_stress_force_average.md)
(default `-yes`). A node that belongs to several elements of the target groups
receives the mean of the contributions of those elements.

The calculation reads the stresses that the elements stored at their integration
points, so `materi_stress` must be an active unknown and `options_element_dof`
must be `-yes` (the default). The values are taken from a solved time step, so at
least one time step must have been calculated.

## Syntax

```
post_calcul -materi_stress -force
post_calcul_materi_stress_force_element_group <group_0> <group_1> ...
post_calcul_materi_stress_force_reference_point <x_0> <y_0> [<z_0>] ...
post_calcul_materi_stress_force_direction_exclude <dir_x> <dir_y> <dir_z>
post_calcul_materi_stress_force_direction_include <dir_x> <dir_y> <dir_z>
post_calcul_materi_stress_force_average -yes | -no
post_calcul_materi_stress_force_outer -yes | -no
post_calcul_materi_stress_force_plot_switch <switch_0> <switch_1> ...
post_calcul_materi_stress_force_thickness_switch <switch_0> <switch_1> ...
```

The element group record is mandatory. In 3D the reference point and one of the
two direction records are mandatory; in 2D the direction records and the
thickness switches are accepted but have no effect.

## Parameters

| Parameter | Meaning |
| --- | --- |
| `post_calcul_materi_stress_force_element_group` | Mandatory list of the element groups whose elements produce section forces and moments. |
| `post_calcul_materi_stress_force_reference_point` | One point per element group; it fixes the thickness direction. Mandatory in 3D; in 2D the default (0,0) is used with a warning. |
| `post_calcul_materi_stress_force_direction_exclude` | 3D: faces whose normal points along this direction are neglected. |
| `post_calcul_materi_stress_force_direction_include` | 3D: faces whose normal is perpendicular to this direction are neglected. |
| `post_calcul_materi_stress_force_average` | `-yes` (default) gives the middle-plane nodes of `-quad9` and `-hex27` elements the mean of the two end faces; `-no` gives them nothing. |
| `post_calcul_materi_stress_force_outer` | `-yes` gives values only to the end-face nodes at the largest distance from the reference point; `-no` (default) gives values to all end-face nodes. |
| `post_calcul_materi_stress_force_plot_switch` | One switch per vector item (three in 2D, four in 3D); `-yes` inverts the plot components of that item. |
| `post_calcul_materi_stress_force_thickness_switch` | One switch per element group; in 3D `-no` (default) makes the shortest edge of the end face the thickness direction and `-yes` the longest. |
| `post_calcul_materi_stress_force_direction_exclude_epsilon` | Tolerance of the exclusion test; default `1.e-8`. |
| `post_calcul_materi_stress_force_direction_include_epsilon` | Tolerance of the inclusion test; default `1.e-8`. |

The result items, per node:

| Parameter | Meaning |
| --- | --- |
| `norx_sig`, `nory_sig` | 2D normal force per unit length, global plot components. |
| `nors_sig` | 2D normal force per unit length, signed physical value, positive for tension. |
| `shex_sig`, `shey_sig` | 2D shear force per unit length, global plot components. |
| `shes_sig` | 2D shear force per unit length, physical magnitude, always positive. |
| `momx_sig`, `momy_sig` | 2D moment per unit length, global plot components. |
| `moms_sig` | 2D moment per unit length, signed physical value. |
| `norx_sig`, `nory_sig`, `norz_sig` | 3D normal force per unit length, global plot components. |
| `nors_sig` | 3D normal force per unit length, signed physical value, positive for tension. |
| `shex_sig`, `shey_sig`, `shez_sig` | 3D shear force per unit length, global plot components. |
| `shes_sig` | 3D shear force per unit length, physical magnitude, always positive. |
| `mom1x_sig`, `mom1y_sig`, `mom1z_sig` | 3D moment with the thickness arm, per unit length, global plot components. |
| `mom1s_sig` | 3D moment with the thickness arm, signed physical value. |
| `mom2x_sig`, `mom2y_sig`, `mom2z_sig` | 3D moment with the length arm, per unit length, global plot components. |
| `mom2s_sig` | 3D moment with the length arm, signed physical value. |

## Example

A 2 x 1 strip of two `-quad4` elements, clamped at the left edge and moved down
by 0.001 at the right edge, with the reference point far above the strip so that
the thickness direction is the y direction:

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

The file `materi_stress_force.100` has one line per node. In this simple shear
state the shear force `shes_sig` is 0.1082 at every node, the normal force
`nors_sig` is 0, and the moment `moms_sig` is -0.1082 at the clamped left edge
and +0.1082 at the right edge.

## Output

With `post_calcul -materi_stress -force` the items are written per node to
`node_dof_calcul`, one slot per item, in the order of the table above. The prints
name the items without the leading dash:
[control_print_materi_stress_force](control_print_materi_stress_force.md) writes
an ASCII table with one line per node, `control_print_dx` writes one object per
scalar item and one rank-1 object per vector item (named after its first
component) to a `.dx` file, and [control_print_vtk](control_print_vtk.md)
writes one field per item. The record `post_calcul_label` lists the
generated item names in the order of `node_dof_calcul`. In a `post_point` the nodal values are
interpolated with the shape functions of the element that contains the point and
written to `post_point_dof_calcul`. A `post_line` or `post_quadrilateral` record
together with `-force` stops the run with an error, because the calculation is
nodal.

## Notes

- The element groups may contain only `-quad4`/`-quad9` elements in 2D and only
  `-hex8`/`-hex27` elements in 3D. Any other element type in a target group
  stops the run with an error. The check runs on the final mesh, in the control
  block that has a `control_timestep`.
- The x, y and z items are global plot components: the vector is drawn along the
  thickness direction of the face, oriented toward the reference point, so the
  components are convenient for plots and only the `s` item is the physical
  value. The `s` item of the normal force and of the moments is signed, the `s`
  item of the shear force is positive.
- In 3D the direction record must leave exactly four faces of an element
  consistent with it; otherwise the element is skipped with a warning. The two
  end faces are the two candidates whose normal is most perpendicular to the
  thickness direction; the pair must point to opposite sides of the element. A
  distorted element can make the choice ambiguous; it is then skipped with a
  warning.
- In a face, the thickness edge is the shortest of the two in-face edges. With
  [post_calcul_materi_stress_force_thickness_switch](post_calcul_materi_stress_force_thickness_switch.md)
  `-yes` it is the longest. A face with two equal edges is resolved with the
  reference point direction.
- When the reference point of an element group coincides with the centroid of an
  element, that element contributes nothing and a warning is printed.
- The quadrature of the element internal forces follows the element itself:
  Gauss or Lobatto, `-minimal` or `-maximal`, the `-reduced` rule and the
  selective reduced integration of a `-quad4`/`-hex8` shear part. An axisymmetric
  element of a `-lobatto` group whose Lobatto points lie on the axis is
  integrated with Gauss in the solver, and the section forces follow that
  rule.
- When the integration-point stresses of an element are all zero, which happens
  in some 3D models with the `derivatives` keyword, the recovered nodal stresses
  are interpolated to the integration points with a warning.
- The statics are exact only when the internal forces are in equilibrium with the
  loads, which is the converged quasi-static solution. In a coarse or
  unconverged run the recovered stress field is not in equilibrium and the
  section forces deviate from the free-body values.
- The values are per unit length. In an axisymmetric model the internal forces
  carry the circumference `2 * pi * r`, so dividing by `2 * pi * radius` of the
  element centroid gives the force per unit circumference.

## Differences with the Professional version

- A square end face in 3D has no shortest direction. The GNU breaks the tie with
  the reference point, so the section frame is a valid frame. The Professional
  binary produces a degenerate frame in that case, with zero vector components
  and the moment in the `mom2` slot. With
  [post_calcul_materi_stress_force_thickness_switch](post_calcul_materi_stress_force_thickness_switch.md)
  `-yes`, which the Professional examples use for square sections, the two agree;
  the default `-no` is the same in both. This is the row `C3` of
  [DIVERGENCES-PROFESSIONAL.md](../DIVERGENCES-PROFESSIONAL.md).

## See also

- [post_calcul_materi_stress_force_sig_records](post_calcul_materi_stress_force_sig_records.md)
- [post_calcul_materi_stress_force_element_group](post_calcul_materi_stress_force_element_group.md)
- [post_calcul_materi_stress_force_reference_point](post_calcul_materi_stress_force_reference_point.md)
- [post_calcul_materi_stress_force_average](post_calcul_materi_stress_force_average.md)
- [post_calcul_materi_stress_force_outer](post_calcul_materi_stress_force_outer.md)
- [post_calcul_materi_stress_force_plot_switch](post_calcul_materi_stress_force_plot_switch.md)
- [post_calcul_materi_stress_force_thickness_switch](post_calcul_materi_stress_force_thickness_switch.md)
- [post_calcul_materi_stress_force_direction_exclude](post_calcul_materi_stress_force_direction_exclude.md)
- [post_calcul_materi_stress_force_direction_include](post_calcul_materi_stress_force_direction_include.md)
- [control_print_materi_stress_force](control_print_materi_stress_force.md)
- [post_element_force](post_element_force.md)
- [post_point](post_point.md)

## History

The values were first taken as an integral of the recovered stress field over the
section, and later as an integral of the element integration-point stresses. They
are now the equilibrium resultants of the element internal forces. The plot
direction of the section frame was aligned to the direction toward the reference
point, and the square-face tie was resolved with the reference point.
