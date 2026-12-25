# materi_plasti_generalised_non_associate_cam_clay_for_bonded_soils_history

Initialization record that adds the two history variables of the bonded-soil Cam Clay model, the stress memory and the bonding, to the nodal dof records.

**Status:** complete

## Description

`materi_plasti_generalised_non_associate_cam_clay_for_bonded_soils_history`
is an initialization record. It adds two scalar history dofs to the
`node_dof` records for an element group with
`group_materi_plasti_generalised_non_associate_cam_clay_for_bonded_soils`:

| Dof | Meaning |
|---|---|
| `gencamhis0` | `p_s`, the stress memory of the unbonded soil. |
| `gencamhis1` | `p_m`, the bonding; the tensile strength follows as `p_t = k p_m`. |

No value follows the keyword; the two variables are fixed. Give both
initial values yourself, for example with
[control_reset_dof](control_reset_dof.md). The law requires
`gencamhis0` > 0 and `gencamhis1` >= 0; otherwise the run stops with
`Error: group_materi_plasti_generalised_non_associate_cam_clay_for_bonded_soils`
`needs an initial p_s > 0 and p_m >= 0.`.

The record is the only history initialization of the model: the group
record fails its data check without it, and the history dofs are shared
with `materi_history_variables` and the other `materi_plasti_*_history`
records, so it cannot be combined with them.

## Syntax

```
materi_velocity
materi_displacement
materi_strain_total
materi_strain_plasti
materi_stress
materi_plasti_generalised_non_associate_cam_clay_for_bonded_soils_history
end_initia
```

The record takes no index and no value.

## Parameters

| Parameter | Meaning |
|---|---|
| `gencamhis0` | Stress memory `p_s` of the material point (dof name). |
| `gencamhis1` | Bonding `p_m` of the material point (dof name). |

## Example

One axisymmetric quad4 of the bonded-soil model in isotropic
compression, with `p_s = 100` and `p_m = 50` as initial state and
`k = 0.1`:

```tochnog
echo -no
number_of_space_dimensions 2
materi_velocity
materi_displacement
materi_strain_total
materi_strain_plasti
materi_stress
materi_plasti_generalised_non_associate_cam_clay_for_bonded_soils_history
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
bounda_time 2 0. -0.2 100. -0.2
bounda_dof 3 -geometry_line 3 -velx
bounda_time 3 0. -0.2 100. -0.2
group_type 0 -materi
group_materi_memory 0 -total_linear
group_materi_elasti_young 0 10000.
group_materi_elasti_poisson 0 0.25
group_materi_plasti_generalised_non_associate_cam_clay_for_bonded_soils 0 0.9 0.4 1.1 0.9 0.4 1.2 10. 0. 5. 0. 0.1
group_axisymmetric 0 -yes
post_point 1 0.5 0.5
control_reset_dof 1 -sigxx -sigyy -sigzz
control_reset_value_constant 1 -100.
control_reset_dof 2 -gencamhis0
control_reset_value_constant 2 100.
control_reset_dof 3 -gencamhis1
control_reset_value_constant 3 50.
control_timestep 20 0.01 0.1
target_item 0 -post_point_dof 1 -gencamhis0
target_value 0 157.465 0.05
target_item 1 -post_point_dof 1 -gencamhis1
target_value 1 39.8454 0.005
end_data
```

On the isotropic axis the stress memory grows with the plastic volume
strain to 157.465, while the bonding decays to 39.8454.

## Notes

- The dof names `gencamhis0` and `gencamhis1` are usable in
  `target_item`, `post_point_dof`, plot filters and control resets.
- A second history initialization in the same input stops the run with
  `Error: materi_plasti_generalised_non_associate_cam_clay_for_bonded_soils_history`
  `cannot be combined with another history initialisation (materi_history_variables or materi_plasti_*_history).`
- The group record needs `materi_stress` and `materi_strain_plasti` in
  addition to this record.

## Differences with the Professional version

- The bonded-soil model including these history variables is defined in
  the GNU version from the Nova bonded-soil model and its literature,
  not from the Professional program: the manual gives no parameter
  list, and the Professional binary registers the group record without
  running a one-element test. The eleven values of the group record are
  `mu_f alpha_f M_f mu_g alpha_g M_g rho_s xi_s rho_m xi_m k`. See the
  `GENCAM-BONDED-DEFINITION` row of
  [DIVERGENCES-PROFESSIONAL.md](../DIVERGENCES-PROFESSIONAL.md).

## See also

- [group_materi_plasti_generalised_non_associate_cam_clay_for_bonded_soils](group_materi_plasti_generalised_non_associate_cam_clay_for_bonded_soils.md)
- [materi_strain_plasti_generalised_non_associate_cam_clay_for_bonded_soils](materi_strain_plasti_generalised_non_associate_cam_clay_for_bonded_soils.md)
- [materi_history_variable](materi_history_variable.md)
- [control_reset_dof](control_reset_dof.md)

## History

- 2026-11-24: model implemented from the literature by owner decision
  (class D `GENCAM-BONDED-DEFINITION`).
- Tests: `materi_plasti_gencam_bonded_iso1` (dofs),
  `materi_plasti_gencam_bonded_error2` (combination of history
  initializations).
