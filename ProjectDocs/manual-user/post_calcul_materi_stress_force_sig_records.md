# post_calcul_materi_stress_force_sig_records

Names the result items of `post_calcul -materi_stress -force` so that a check can address them by name.

**Status:** complete

## Description

The section force calculation of `post_calcul -materi_stress -force` writes its
results per node to `node_dof_calcul`, one slot per item; see
[post_calcul_materi_stress_force](post_calcul_materi_stress_force.md). Each item
has a name, and every name is accepted as the value name of a `target_item`
record, so a check can ask for `-nory_sig` or `-moms_sig` instead of counting
slots.

The names are grouped per vector item: the normal force, the shear force and the
moment in 2D; the normal force, the shear force, moment 1 and moment 2 in 3D.
Each group has one global plot component per space dimension and one scalar item
with the letter `s`.

The names are registered in `db_records.cc` and resolved in `exit_tn()` in
`miscel.cc`: the routine compares the name with the item names that `calculate()`
in `calcul.cc` generated for the items of `post_calcul`, and takes the position
of the match as the slot in `node_dof_calcul`.

## Syntax

```
target_item  <index> -node_dof_calcul <node> -<item>
target_value <index> <value> <tolerance>
```

The numeric form of the same check gives the slot directly:

```
target_item  <index> -node_dof_calcul <node> <slot>
target_value <index> <value> <tolerance>
```

## Parameters

| Parameter | Meaning |
| --- | --- |
| `index` | Index that couples the `target_item` and `target_value` records. |
| `node` | Node index of the value to check. |
| `<item>` | One of the item names of the tables below, written with a leading dash. |
| `slot` | Position of the item in `node_dof_calcul`, counted over all items of `post_calcul` from 0; the first item of the `-force` family is 0 when `-force` is the first item of `post_calcul`. |
| `value`, `tolerance` | Wanted value and its tolerance. |

The 2D items:

| Parameter | Meaning |
| --- | --- |
| `norx_sig`, `nory_sig` | Normal force per unit length, global plot components in the thickness direction of the face. |
| `nors_sig` | Normal force per unit length, signed physical value, positive for tension. |
| `shex_sig`, `shey_sig` | Shear force per unit length, global plot components. |
| `shes_sig` | Shear force per unit length, magnitude, always positive. |
| `momx_sig`, `momy_sig` | Moment per unit length, global plot components. |
| `moms_sig` | Moment per unit length, signed physical value. |

The 3D items:

| Parameter | Meaning |
| --- | --- |
| `norx_sig`, `nory_sig`, `norz_sig` | Normal force per unit length, global plot components. |
| `nors_sig` | Normal force per unit length, signed physical value, positive for tension. |
| `shex_sig`, `shey_sig`, `shez_sig` | Shear force per unit length, global plot components. |
| `shes_sig` | Shear force per unit length, magnitude, always positive. |
| `mom1x_sig`, `mom1y_sig`, `mom1z_sig` | Moment about the thickness direction per unit length, global plot components. |
| `mom1s_sig` | Moment about the thickness direction, signed physical value. |
| `mom2x_sig`, `mom2y_sig`, `mom2z_sig` | Moment about the length direction per unit length, global plot components. |
| `mom2s_sig` | Moment about the length direction, signed physical value. |

## Example

The 2 x 1 strip of two `-quad4` elements of
[post_calcul_materi_stress_force](post_calcul_materi_stress_force.md), with the
shear force of the clamped left node checked by its name:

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
target_item 0 -node_dof_calcul 4 -shes_sig
target_value 0 0.108173076923 1.e-6
end_data
```

The value of `shes_sig` at node 4 is 0.108173076923, so the run completes with
the target met.

## Notes

- The names work only after `post_calcul -materi_stress -force` has generated
  them; a name that is not found among the items of `post_calcul` is a data error
  for `target_item`.
- The x, y and z items are plot components, not physical force components: the
  vector is drawn along the thickness direction of the face, oriented toward the
  reference point of
  [post_calcul_materi_stress_force_reference_point](post_calcul_materi_stress_force_reference_point.md).
  The `s` item is the physical value; the shear `s` item is always positive.
- The numeric form and the name form address the same slot, so the two can be
  mixed in one input file.
- The prints of the family write the same names without the leading dash:
  [control_print_materi_stress_force](control_print_materi_stress_force.md) in
  its header line, `control_print_dx` as object names, and
  [control_print_vtk](control_print_vtk.md) as field names. The record
  `post_calcul_label` and [post_calcul_label](post_calcul_label.md) list the
  generated names with the leading dash.

## Differences with the Professional version

No known differences.

## See also

- [post_calcul_materi_stress_force](post_calcul_materi_stress_force.md)
- [post_calcul_materi_stress_force_reference_point](post_calcul_materi_stress_force_reference_point.md)
- [post_calcul_materi_stress_force_plot_switch](post_calcul_materi_stress_force_plot_switch.md)
- [control_print_materi_stress_force](control_print_materi_stress_force.md)
- [post_element_force](post_element_force.md)
