# materi_plasti_camclay_history

Initialization record that adds the two history variables of the Modified Cam Clay law, the void ratio and the preconsolidation pressure, to the nodal dof records.

**Status:** complete

## Description

`materi_plasti_camclay_history` is an initialization record. It adds
two scalar history dofs to the `node_dof` records for an element group
with `group_materi_plasti_camclay`: `cchis0` for the void ratio `e`
and `cchis1` for the preconsolidation pressure `p0`. No value follows
the keyword; the two variables are fixed.

The law updates both dofs every step: the void ratio from the
volumetric strain, `de = -(1 + e) dev`, and `p0` from the plastic
volumetric strain, `dp0 = devp * p0 * (1 + e)/(lambda - kappa)`.
Set the initial state yourself, for example with
[control_reset_dof](control_reset_dof.md) and
`control_reset_value_constant`.

`group_materi_plasti_camclay` needs this record, or the generic
`materi_history_variables`, together with `materi_stress` and
`materi_strain_plasti`. When `p0` is still zero or negative at the
first plastic evaluation and the group record carries a fourth value
`N`, the law derives `p0` from the void ratio and the current pressure
through the normal compression line; otherwise the run stops with
`Error: GROUP_MATERI_PLASTI_CAMCLAY needs initial p0.`.

## Syntax

```
materi_velocity
materi_displacement
materi_strain_total
materi_strain_plasti
materi_stress
materi_plasti_camclay_history
end_initia
```

The record takes no index and no value. Place it in the initialization
part with the mechanical records of the model.

The two history dofs can be reset and reported under their own names:

```
control_reset_dof             2  -cchis0
control_reset_value_constant  2  0.627
control_reset_dof             3  -cchis1
control_reset_value_constant  3  207.0
```

## Parameters

| Parameter | Meaning |
|---|---|
| `cchis0` | Void ratio `e` of the material point. |
| `cchis1` | Preconsolidation pressure `p0` of the material point. |

Both are scalar dofs of the nodal records; the initial values are given
with `node_dof` or with a control reset.

## Example

A single axisymmetric element of `group_materi_plasti_camclay`
(Weald clay parameters, `M` 0.882, `kappa` 0.031, `lambda` 0.088)
consolidated at a pressure of 207 kPa, then sheared undrained for ten
steps:

```tochnog
echo -no
number_of_space_dimensions 2
materi_velocity
materi_displacement
materi_strain_total
materi_strain_plasti
materi_stress
materi_plasti_camclay_history
end_initia
node 1  0 0
node 2  1 0
node 3  0 1
node 4  1 1
element 1  -quad4 1 2 3 4
geometry_line 0  0. 0. 0. 1. 1.e-5
geometry_line 1  0. 0. 1. 0. 1.e-5
geometry_line 2  0. 1. 1. 1. 1.e-5
geometry_line 3  1. 0. 1. 1. 1.e-5
bounda_dof 0 -geometry_line 0 -velx
bounda_time 0 0. 0. 100. 0.
bounda_dof 1 -geometry_line 1 -vely
bounda_time 1 0. 0. 100. 0.
bounda_dof 2 -geometry_line 2 -vely
bounda_time 2 0. -1. 100. -1.
bounda_dof 3 -geometry_line 3 -velx
bounda_time 3 0. 0.5 100. 0.5
group_type 0 -materi
group_materi_memory 0 -total_linear
group_materi_plasti_camclay 0 0.882 0.031 0.088
group_materi_elasti_camclay_g 0 3000.
group_materi_elasti_camclay_pressure_min 0 1.
group_axisymmetric 0 -yes
post_point 1 0.5 0.5
control_reset_dof 1 -sigxx -sigyy -sigzz
control_reset_value_constant 1 -207.
control_reset_dof 2 -cchis0
control_reset_value_constant 2 0.627
control_reset_dof 3 -cchis1
control_reset_value_constant 3 207.0
control_timestep 20 0.001 0.01
target_item 0 -post_point_dof 1 -cchis1
target_value 0 220.875 1.e-3
target_item 1 -post_point_dof 1 -cchis0
target_value 1 0.627 1.e-5
end_data
```

The shear test is undrained, so the void ratio `cchis0` keeps its
initial value 0.627, while the preconsolidation pressure `cchis1` grows
from 207 to 220.875.

## Notes

- The two history variables live in the same dof block as
  `materi_history_variables`: a second history initialization in the same
  input replaces the dof index of the first, so declare only one (only the
  bonded-soil Cam clay history is refused with another).
- The dof names are the same names the Professional uses, so
  `-cchis0` and `-cchis1` work in `target_item`,
  `post_point_dof`, plot filters and control resets.
- The group record reads `index M kappa lambda`. A legacy input with a
  fourth value `N` is still accepted when `p0` has not been
  initialized.

## Differences with the Professional version

No known differences.

## See also

- [materi_history_variable](materi_history_variable.md)
- [materi_strain_plasti_camclay](materi_strain_plasti_camclay.md)
- [group_materi_elasti_camclay_pressure_min](group_materi_elasti_camclay_pressure_min.md)
- [control_reset_dof](control_reset_dof.md)

## History

- 2023-10-25: verified on the undrained triaxial compression of Weald
  clay (`validation_13`) against the Professional binary: final `p0`
  262.3, `cchis0` 0.627.
