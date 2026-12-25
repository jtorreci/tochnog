# post_calcul_materi_stress_force_average

Sets whether the middle-plane nodes of `-quad9` and `-hex27` elements receive the average of the two end faces.

**Status:** complete

## Description

`post_calcul_materi_stress_force_average` belongs to the section force
calculation of `post_calcul -materi_stress -force`; see
[post_calcul_materi_stress_force](post_calcul_materi_stress_force.md).

A `-quad9` or `-hex27` element has, next to the two end faces of the section, a
plane of nodes in between. With `-yes`, the default, those middle-plane nodes
receive the mean of the values of the two end faces, so that every node of the
element carries a section value. With `-no` they receive nothing, and only the
end faces are filled.

The averaging is done in the numerical integration of `calcul_force.cc`
(`msf_element_contribution_2d()` and `msf_element_contribution_3d()`). A
`-quad4` or `-hex8` element has no middle-plane nodes, so the record has no
effect on it. The values of the middle-plane nodes are also marked in the
per-node record that the print of
[control_print_materi_stress_force](control_print_materi_stress_force.md) uses, so
its `-primary` method leaves exactly those nodes out and its `-all` method
prints them.

## Syntax

```
post_calcul_materi_stress_force_average -yes | -no
```

## Parameters

| Parameter | Meaning |
| --- | --- |
| `-yes` | The middle-plane nodes of `-quad9` and `-hex27` elements receive the mean of the two end faces (default). |
| `-no` | The middle-plane nodes receive nothing. |

## Example

One `-quad9` element, clamped at the left edge and moved down by 0.001 at the
right edge, with the averaging switched off:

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
post_calcul_materi_stress_force_average -no
post_calcul -materi_stress -force
control_timestep 1 1 1
control_print_materi_stress_force 100 -all
end_data
```

In `materi_stress_force.100` the three nodes of the middle plane are 0, while the
end-face nodes carry a shear force `shes_sig` of 0.1565. With the default `-yes`
the middle-plane nodes carry the mean of the two faces, which is -0.0783 for
`moms_sig`.

## Notes

- The record is one switch without an index and applies to every element of all
  target groups of the `-force` calculation.
- Only the values `-yes` and `-no` are accepted; another value is a data error
  for `post_calcul_materi_stress_force_average`.
- The averaging is not applied with
  [post_calcul_materi_stress_force_outer](post_calcul_materi_stress_force_outer.md)
  `-yes`: that record gives values only to the end-face nodes, so the
  middle-plane nodes stay empty whatever this switch says.
- A node that receives an averaged contribution from one element and a primary
  contribution from another element is marked as averaged, so the `-primary`
  print skips it.

## Differences with the Professional version

No known differences.

## See also

- [post_calcul_materi_stress_force](post_calcul_materi_stress_force.md)
- [post_calcul_materi_stress_force_outer](post_calcul_materi_stress_force_outer.md)
- [control_print_materi_stress_force](control_print_materi_stress_force.md)

## History

Until the numerical integration existed, every node was a primary node and the
`-all` and `-primary` prints gave the same lines.
