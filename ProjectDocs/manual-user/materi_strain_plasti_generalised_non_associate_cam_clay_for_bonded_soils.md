# materi_strain_plasti_generalised_non_associate_cam_clay_for_bonded_soils

Adds the plastic strain of the bonded-soil Cam clay model to the `node_dof` records under its own dof names.

**Status:** complete

## Description

This initialization record declares a second plastic strain tensor in the
nodal database for the generalised non-associate Cam clay model of bonded
soils, with the six dof names `eppgencamxx`, `eppgencamxy`, `eppgencamxz`,
`eppgencamyy`, `eppgencamyz` and `eppgencamzz`. It lets the plastic strain of
that law be printed or plotted apart from the plastic strain of other laws of
the same model.

The tensor uses the six-component layout of `materi_strain_plasti`, component
by component. The dof is fed only in element groups that contain
[group_materi_plasti_generalised_non_associate_cam_clay_for_bonded_soils](group_materi_plasti_generalised_non_associate_cam_clay_for_bonded_soils.md);
in every other group it stays 0.

## Syntax

```
materi_strain_plasti_generalised_non_associate_cam_clay_for_bonded_soils
```

The record is written in the initialization part, before `end_initia`, and
takes no values. `materi_strain_plasti` must be in the same initialization
part, as the group record requires it, and the law needs
[materi_plasti_generalised_non_associate_cam_clay_for_bonded_soils_history](materi_plasti_generalised_non_associate_cam_clay_for_bonded_soils_history.md)
with its initial values `gencamhis0` (stress memory) and `gencamhis1`
(bonding).

## Parameters

| Parameter | Meaning |
|---|---|
| (none) | The record takes no values. |

## Example

```tochnog
echo -no
number_of_space_dimensions 1
materi_velocity
materi_displacement
materi_strain_total
materi_strain_plasti
materi_strain_plasti_generalised_non_associate_cam_clay_for_bonded_soils
materi_plasti_generalised_non_associate_cam_clay_for_bonded_soils_history
materi_stress
end_initia
node 1  0
node 2  1
element 1  -bar2 1 2
bounda_dof 0  1 -velx
bounda_time 0  0.
bounda_dof 1  2 -velx
bounda_time 1  -1.
group_type 0  -materi
group_materi_memory 0  -total_linear
group_materi_elasti_young 0  10000.
group_materi_elasti_poisson 0  0.25
group_materi_plasti_generalised_non_associate_cam_clay_for_bonded_soils 0
  0.9 0.4 1.1 0.9 0.4 1.2 10. 0. 5. 0. 0.1
control_reset_dof 1 -sigxx -sigyy -sigzz
control_reset_value_constant 1 -100.
control_reset_dof 2 -gencamhis0
control_reset_value_constant 2 100.
control_reset_dof 3 -gencamhis1
control_reset_value_constant 3 50.
control_timestep 10  0.001 0.02
target_item 0 -node_dof 1 -sigxx
target_value 0 -179.391 1.e-3
target_item 1 -node_dof 1 -eppgencamxx
target_value 1 -0.0131799 1.e-5
end_data
```

The bar starts from an isotropic pressure of 100 with a stress memory of 100
and a bonding of 50; the step yields in the bonded-soil law and the dedicated
dof follows it: `eppgencamxx` = `eppxx` = -0.0131799 at node 1.

## Output

Six dofs, `eppgencamxx` to `eppgencamzz`, in the `node_dof` records; see
[node_dof_family](node_dof_family.md).

## Notes

- Without the initialization record the dof names do not exist; a target or a
  print on `eppgencamxx` stops with `I do not know : -eppgencamxx`.
- The history record of this law shares one dof block with the other history
  initializations (`materi_history_variables`, `materi_plasti_diprisco_history`,
  `materi_plasti_hypo_history`, `materi_plasti_camclay_history`) and cannot be
  combined with any of them; the program stops with an error when both are
  declared.
- The nodal values are recovered from the integration points with the same
  weights as `materi_strain_plasti`, so in a group where this law is the only
  law the components equal `epp*` at every node.
- A group that holds no bonded-soil record leaves the dof at 0, even when
  another plastic law yields there.
- When several plastic laws share one group, every active model's dof of this
  family receives the same plastic strain increment of the point; the strain
  is not split between the yield surfaces.

## Differences with the Professional version

No known differences for this record and its dof (row
`STRAIN-PLASTI-MODEL-DOFS` of
[DIVERGENCES-PROFESSIONAL.md](../DIVERGENCES-PROFESSIONAL.md)). The bonded-soil
model itself has row `GENCAM-BONDED-DEFINITION`: the Professional manual gives
no parameters for it, the GNU follows the published bonded-soil Cam clay model
with eleven values after the group index, and the Professional binary refuses
the record.

## See also

- [materi_strain_plasti_camclay](materi_strain_plasti_camclay.md)
- [materi_plasti_generalised_non_associate_cam_clay_for_bonded_soils_history](materi_plasti_generalised_non_associate_cam_clay_for_bonded_soils_history.md)
- [group_materi_plasti_generalised_non_associate_cam_clay_for_bonded_soils](group_materi_plasti_generalised_non_associate_cam_clay_for_bonded_soils.md)

## History

Added with the per-model plastic strain records of the manual 4.38. The rule
that the dof is filled only in the groups of its model was completed under
C107 (2026-11-04).
