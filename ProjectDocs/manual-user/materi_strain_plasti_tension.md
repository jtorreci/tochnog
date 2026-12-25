# materi_strain_plasti_tension

Adds the plastic strain of the tension model to the `node_dof` records under its own dof names.

**Status:** complete

## Description

`materi_strain_plasti_tension` is an initialization record. It declares a
second plastic strain tensor in the nodal database, with the six dof names
`epptexx`, `epptexy`, `epptexz`, `eppteyy`, `eppteyz` and `epptezz`, so that
the plastic strain of the tension law can be printed or plotted apart from the
plastic strain of the other laws of the model.

The tensor uses the six-component layout of `materi_strain_plasti`, component
by component. The dof is fed only in element groups that contain a tension
record, [group_materi_plasti_tension](group_materi_plasti_tension.md) or
`group_materi_plasti_tension_direct`; in every other group it stays 0.

## Syntax

```
materi_strain_plasti_tension
```

The record is written in the initialization part, before `end_initia`, and
takes no values. `materi_strain_plasti` must be in the same initialization
part, as the tension group record requires it.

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
materi_strain_plasti_tension
materi_stress
end_initia
node 1  0
node 2  1
element 1  -bar2 1 2
bounda_dof 0  1 -velx
bounda_time 0  0.
bounda_dof 1  2 -velx
bounda_time 1  1.
group_type 0  -materi
group_materi_elasti_young 0  2.0
group_materi_memory 0  -total_linear
group_materi_plasti_tension 0  1.
control_timestep 0  1. 1.
target_item 0 -node_dof 1 -sigxx
target_value 0 1. 1.e-4
target_item 1 -node_dof 1 -epptexx
target_value 1 0.5 1.e-4
end_data
```

The extended bar stops at the tension limit, `sigxx` 1, and the dedicated dof
holds the plastic strain: `epptexx` = `eppxx` = 0.5 at node 1.

## Output

Six dofs, `epptexx` to `epptezz`, in the `node_dof` records; see
[node_dof_family](node_dof_family.md).

## Notes

- Without the initialization record the dof names do not exist; a target or a
  print on `epptexx` stops with `I do not know : -epptexx`.
- The tension data can be discarded for a whole run with
  [materi_plasti_tension_apply](materi_plasti_tension_apply.md) `-no`; the dofs
  of this record then stay at 0.
- The nodal values are recovered from the integration points with the same
  weights as `materi_strain_plasti`, so in a group where the tension law is the
  only law the components equal `epp*` at every node.
- A group that holds no tension record leaves the dof at 0, even when another
  plastic law yields there.
- When several plastic laws share one group, every active model's dof of this
  family receives the same plastic strain increment of the point; the strain
  is not split between the yield surfaces.

## Differences with the Professional version

No known differences. Row `STRAIN-PLASTI-MODEL-DOFS` of
[DIVERGENCES-PROFESSIONAL.md](../DIVERGENCES-PROFESSIONAL.md) records that this
record and its dof agree with the Professional in labels and values.

## See also

- [materi_strain_plasti_mohr_coul](materi_strain_plasti_mohr_coul.md)
- [materi_plasti_tension_apply](materi_plasti_tension_apply.md)
- [group_materi_plasti_tension](group_materi_plasti_tension.md)

## History

Added with the per-model plastic strain records of the manual 4.42. The rule
that the dof is filled only in the groups of its model was completed under
C107 (2026-11-04).
