# post_calcul_materi_stress_force_outer

Selects whether all end-face nodes or only the outermost ones receive section forces and moments.

**Status:** complete

## Description

`post_calcul_materi_stress_force_outer` belongs to the section force calculation
of `post_calcul -materi_stress -force`; see
[post_calcul_materi_stress_force](post_calcul_materi_stress_force.md).

With `-yes` only the nodes of an end face that lie at the largest distance from
the reference point of their element group receive values. The vectors drawn from
these nodes point out of the structure, which is convenient for a vector plot of
the section forces. With the default `-no` every node of an end face receives
values, which keeps a contour plot of the section forces closed.

The distance is measured from the reference point of
[post_calcul_materi_stress_force_reference_point](post_calcul_materi_stress_force_reference_point.md)
to the node, inside each element, and nodes of the same element within a small
tolerance of the maximum count as outermost. The selection is made in
`msf_element_contribution_2d()` and `msf_element_contribution_3d()` in
`calcul_force.cc`.

## Syntax

```
post_calcul_materi_stress_force_outer -yes | -no
```

## Parameters

| Parameter | Meaning |
| --- | --- |
| `-yes` | Only the end-face nodes at the largest distance from the reference point receive values. |
| `-no` | Every node of the end faces receives values (default). |

## Example

One `-quad9` element, clamped at the left edge and moved down at the right edge,
with the outer nodes selected:

```tochnog
echo -no
number_of_space_dimensions 2
materi_velocity
materi_displacement
materi_stress
end_initia
node 1 0 0
node 2 0.5 0
node 3 1 0
node 4 0 0.5
node 5 0.5 0.5
node 6 1 0.5
node 7 0 1
node 8 0.5 1
node 9 1 1
element 1 -quad9 1 2 3 4 5 6 7 8 9
group_type 0 -materi
group_materi_elasti_young 0 1000
group_materi_elasti_poisson 0 0.3
group_materi_membrane 0 -yes
group_materi_memory 0 -total_linear
bounda_dof 1 1 4 7 -velx -vely
bounda_time 1 0 0 1 0
bounda_dof 2 3 6 9 -vely
bounda_time 2 0 -0.001 1 -0.001
post_calcul_materi_stress_force_element_group 0
post_calcul_materi_stress_force_reference_point 0.5 1000.
post_calcul_materi_stress_force_outer -yes
post_calcul -materi_stress -force
control_timestep 1 1 1
control_print_materi_stress_force 100 -all
end_data
```

The reference point is far above the element, so the two nodes at y = 0 are the
outermost ones. In `materi_stress_force.100` those two nodes carry a shear force
`shes_sig` of 0.1565, and all other nodes, including the three middle-plane
nodes, are 0.

## Notes

- The record is one switch without an index and applies to every element of all
  target groups.
- Only the values `-yes` and `-no` are accepted; another value is a data error
  for `post_calcul_materi_stress_force_outer`.
- With `-yes` the middle-plane nodes of `-quad9` and `-hex27` elements receive
  nothing, whatever
  [post_calcul_materi_stress_force_average](post_calcul_materi_stress_force_average.md)
  says.
- The distance is the distance to the reference point of the element group, so
  the outer nodes are the nodes of the structure surface that is farthest from
  the reference point.

## Differences with the Professional version

No known differences.

## See also

- [post_calcul_materi_stress_force](post_calcul_materi_stress_force.md)
- [post_calcul_materi_stress_force_average](post_calcul_materi_stress_force_average.md)
- [post_calcul_materi_stress_force_reference_point](post_calcul_materi_stress_force_reference_point.md)
