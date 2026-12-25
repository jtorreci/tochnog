# materi_plasti_diprisco_history

Initialization record that adds the history variables of the di Prisco plasticity models to the nodal dof records.

**Status:** complete

## Description

`materi_plasti_diprisco_history` declares the history variables of the
di Prisco plasticity laws and adds them to the `node_dof` records. It is
the per-model form of `materi_history_variables`: the mechanism is the
same, and the record takes the number of variables after the keyword.
The difference is the dof names: with this record the dofs are called
`dipriscohis0`, `dipriscohis1`, ... in the node records, as in the
Professional program. With the generic `materi_history_variables` the
same slots are called `hisv0`, `hisv1`, ....

`group_materi_plasti_diprisco` needs 11 variables:

| Slot | Content |
|---|---|
| `dipriscohis0` .. `dipriscohis8` | The nine components of the history tensor chi. |
| `dipriscohis9` | The parameter beta. |
| `dipriscohis10` | The parameter rc, stored with the sign of the stresses (negative). |

`group_materi_plasti_diprisco_density` needs one more, 12 in total, with
the current void ratio in the last slot.

The tensor chi must not be zero: the law normalizes it by its norm and a
zero tensor stops the run with `Error, illegal history variables for
GROUP_MATERI_PLASTI_DIPRISCO`. Give the initial tensor and the two
parameters yourself, for example with control resets. The group record
also requires `materi_stress` and `materi_strain_plasti`.

## Syntax

```
materi_velocity
materi_displacement
materi_strain_total
materi_strain_plasti
materi_stress
materi_plasti_diprisco_history  11
end_initia
```

The initial values are given in the `node_dof` records, or with
`control_reset_dof` and `control_reset_value_constant`.

## Parameters

| Parameter | Meaning |
|---|---|
| `number_of_history_variables` | Number of scalar history dofs added to the node records: 11, or 12 for the density group. |

## Example

A single axisymmetric quad4 of `group_materi_plasti_diprisco`, undrained
triaxial compression with the Lade elastic law, one step of 1e-4:

```tochnog
echo -no
number_of_space_dimensions 2
materi_velocity
materi_displacement
materi_strain_total
materi_strain_plasti
materi_stress
materi_plasti_diprisco_history 11
end_initia
node 1 0 0
node 2 1 0
node 3 0 1
node 4 1 1
element 1 -quad4 1 2 3 4
geometry_line 0 0 0 0 1 1.e-5
geometry_line 1 0 0 1 0 1.e-5
geometry_line 2 0 1 1 1 1.e-5
geometry_line 3 1 0 1 1 1.e-5
bounda_dof 0 -geometry_line 0 -velx
bounda_time 0 0. 0. 100. 0.
bounda_dof 1 -geometry_line 1 -vely
bounda_time 1 0. 0. 100. 0.
bounda_dof 2 -geometry_line 2 -vely
bounda_time 2 0. -1. 100. -1.
bounda_dof 3 -geometry_line 3 -velx
bounda_time 3 0. 0.5 100. 0.5
group_type 0 -materi
group_axisymmetric 0 -yes
group_materi_memory 0 -total_linear
group_materi_elasti_lade 0 1028. 0.25 0.28
group_materi_plasti_diprisco 0 3.62 0.5 0.0049 18. 10. 0.253 0.1184 -0.2585 -0.1178 1.1
post_point 1 0.5 0.5
control_reset_dof 1 -sigxx -sigyy -sigzz
control_reset_value_constant 1 -100.
control_reset_dof 2 -dipriscohis0 -dipriscohis4 -dipriscohis8
control_reset_value_constant 2 0.57735
control_reset_dof 3 -dipriscohis9
control_reset_value_constant 3 0.0001
control_reset_dof 4 -dipriscohis10
control_reset_value_constant 4 -173.205
control_timestep 20 0.00001 0.0001
control_timestep_iterations 20 3
global_element_dof_from_node_dof -yes
target_item 0 -post_point_dof 1 -dipriscohis10
target_value 0 -173.823 0.005
end_data
```

The initial state is a normally consolidated sample: chi is the
isotropic tensor with 0.57735 on its diagonal, `dipriscohis9` is beta =
0.0001 and `dipriscohis10` is -173.205, the negative of the positive
stress quantity rc of the law. After the step `dipriscohis10` is
-173.823.

## Notes

- The record is the same dof block as `materi_history_variables`: a second
  history initialization in the same input replaces the dof index of the
  first, so declare only one. The count is read after the keyword.
- The dof names `dipriscohis0` .. `dipriscohisN-1` are usable in
  `target_item`, `post_point_dof`, plot filters and control resets.
- The group records `group_materi_plasti_diprisco` and
  `group_materi_plasti_diprisco_density` accept either this record or
  `materi_history_variables`.

## Differences with the Professional version

- For `group_materi_plasti_diprisco_density` the GNU interpolates the
  ten di Prisco parameters with the current void ratio of history
  variable 12, while the Professional uses the loose parameter set only
  (row `DIPRISCO-DENSITY` of
  [DIVERGENCES-PROFESSIONAL.md](../DIVERGENCES-PROFESSIONAL.md)).

## See also

- [group_materi_plasti_diprisco_density](group_materi_plasti_diprisco_density.md)
- [materi_strain_plasti_diprisco](materi_strain_plasti_diprisco.md)
- [materi_history_variable](materi_history_variable.md)
- [control_reset_dof](control_reset_dof.md)
- [global_element_dof_from_node_dof](global_element_dof_from_node_dof.md)

## History

- 2026-12-08: initial chi tensor required; a zero tensor stops with the
  Professional message (BACKLOG `C166`), test
  `test-2026/diprisco_history_zero_error1`.
- 2026-11-07: density interpolation decided as the manual describes
  (class D `DIPRISCO-DENSITY`, BACKLOG `C119`).
- Tests: `test-2026/diprisco_history_zero_error1`,
  `test-2014/mdiprisco_hist`, `test-2014/mstrain_diprisco`.
