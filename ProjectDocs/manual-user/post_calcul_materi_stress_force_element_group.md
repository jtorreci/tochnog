# post_calcul_materi_stress_force_element_group

Lists the element groups whose elements produce the section forces and moments.

**Status:** complete

## Description

`post_calcul_materi_stress_force_element_group` is the mandatory list of element
groups for the section force calculation of `post_calcul -materi_stress -force`;
see [post_calcul_materi_stress_force](post_calcul_materi_stress_force.md).
Without the record the run stops with an error, because the calculation does not
know which elements form the section.

Every element of a listed group takes part in the calculation, and the nodes of
those elements receive the section values. The list is read by
`post_calcul_materi_stress_force_validate()` and by the per-node routines
`msf_calculate_node_2d()` / `msf_calculate_node_3d()` in `calcul_force.cc`.

The position of a group in the list is also the index of that group in the
per-group records: the reference point and the thickness switch of a group are
taken in the order of this list.

## Syntax

```
post_calcul_materi_stress_force_element_group <group_0> <group_1> ...
```

## Parameters

| Parameter | Meaning |
| --- | --- |
| `group_i` | Element group that produces section forces and moments. At least one group is required. |

## Example

The 2 x 1 strip of two `-quad4` elements of
[post_calcul_materi_stress_force](post_calcul_materi_stress_force.md), whose
elements belong to group 0:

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

Both elements belong to group 0, so `materi_stress_force.100` has a line for
every node of the strip, with a shear force `shes_sig` of 0.1082.

## Notes

- The record has no index: one list is shared by all `-force` items of the
  calculation.
- A run without the record stops with the error `post_calcul -materi_stress
  -force requires post_calcul_materi_stress_force_element_group`.
- An element without an `element_group` record belongs to group 0.
- The listed groups may contain only `-quad4` and `-quad9` elements in 2D and
  only `-hex8` and `-hex27` elements in 3D; any other element type stops the run
  with an error. The check runs on the final mesh, in the control block that has
  a `control_timestep`.
- Element groups that are not listed contribute nothing, but their nodes can
  still receive values from a listed element that contains them.

## Differences with the Professional version

No known differences.

## See also

- [post_calcul_materi_stress_force](post_calcul_materi_stress_force.md)
- [post_calcul_materi_stress_force_reference_point](post_calcul_materi_stress_force_reference_point.md)
- [post_calcul_materi_stress_force_thickness_switch](post_calcul_materi_stress_force_thickness_switch.md)
- [post_calcul_materi_stress_force_sig_records](post_calcul_materi_stress_force_sig_records.md)
