# post_calcul_materi_stress_force_plot_switch

Inverts the plot direction of a section force vector item, item by item.

**Status:** complete

## Description

`post_calcul_materi_stress_force_plot_switch` belongs to the section force
calculation of `post_calcul -materi_stress -force`; see
[post_calcul_materi_stress_force](post_calcul_materi_stress_force.md).

The section forces are stored as a vector item with one global plot component
per space dimension and one scalar item with the physical value. A switch `-yes`
takes the negative of the plot components of that item, so its vectors are drawn
in the other direction, for example when the reference point of
[post_calcul_materi_stress_force_reference_point](post_calcul_materi_stress_force_reference_point.md)
puts the arrows on the wrong side of a plot. The scalar `s` item of the same
force is not changed: the sign conventions of the physical values are always the
same.

There is one switch per vector item: three in 2D, for the normal force, the shear
force and the moment, and four in 3D, for the normal force, the shear force,
moment 1 and moment 2. In the order of the items they are the normal force,
`she`, `mom` (2D) or `mom1`, `mom2` (3D). The switches are read in
`msf_calculate_node_2d()` and `msf_calculate_node_3d()` and applied in
`msf_element_contribution_2d()` and `msf_element_contribution_3d()` in
`calcul_force.cc`.

## Syntax

```
post_calcul_materi_stress_force_plot_switch <sw_nor> <sw_she> <sw_mom>
post_calcul_materi_stress_force_plot_switch <sw_nor> <sw_she> <sw_mom1> <sw_mom2>
```

The first form is for 2D, the second for 3D.

## Parameters

| Parameter | Meaning |
| --- | --- |
| `sw_nor` | `-yes` inverts the plot components of the normal force, `-no` (default) keeps them. |
| `sw_she` | `-yes` inverts the plot components of the shear force, `-no` (default) keeps them. |
| `sw_mom` | 2D: `-yes` inverts the plot components of the moment, `-no` (default) keeps them. |
| `sw_mom1` | 3D: `-yes` inverts the plot components of moment 1, `-no` (default) keeps them. |
| `sw_mom2` | 3D: `-yes` inverts the plot components of moment 2, `-no` (default) keeps them. |

## Example

The 2 x 1 strip of two `-quad4` elements of
[post_calcul_materi_stress_force](post_calcul_materi_stress_force.md), with the
plot direction of the shear force inverted:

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
post_calcul_materi_stress_force_plot_switch -no -yes -no
post_calcul -materi_stress -force
control_timestep 1 1 1
control_print_materi_stress_force 100 -all
end_data
```

In `materi_stress_force.100` the shear component `shey_sig` is -0.1082 where it
is +0.1082 without the switch, while `shes_sig` stays +0.1082 at every node.

## Notes

- The number of switches must be exactly 3 in 2D and exactly 4 in 3D; another
  length stops the run with an error.
- Only the values `-yes` and `-no` are accepted for a switch; another value is a
  data error for `post_calcul_materi_stress_force_plot_switch`.
- Without the record, or with a switch `-no`, the plot direction of that item is
  the thickness direction of the face, oriented toward the reference point.
- The `s` items `nors_sig`, `shes_sig`, `moms_sig`, `mom1s_sig` and `mom2s_sig`
  are never inverted.

## Differences with the Professional version

No known differences.

## See also

- [post_calcul_materi_stress_force](post_calcul_materi_stress_force.md)
- [post_calcul_materi_stress_force_reference_point](post_calcul_materi_stress_force_reference_point.md)
- [post_calcul_materi_stress_force_sig_records](post_calcul_materi_stress_force_sig_records.md)
