# materi_strain_plasti_mohr_coul

Adds the plastic strain of the Mohr-Coulomb law to the `node_dof` records under its own dof names.

**Status:** complete

## Description

`materi_strain_plasti_mohr_coul` is an initialization record. It declares a
second plastic strain tensor in the nodal database, with the six dof names
`eppmoxx`, `eppmoxy`, `eppmoxz`, `eppmoyy`, `eppmoyz` and `eppmozz`, so that
the plastic strain of the Mohr-Coulomb law can be printed or plotted apart
from the plastic strain of the other laws of the model.

The tensor uses the six-component layout of `materi_strain_plasti`, component
by component. The dof is fed only in element groups that contain a
Mohr-Coulomb record, [group_materi_plasti_mohr_coul](group_materi_plasti_mohr_coul.md)
or [group_materi_plasti_mohr_coul_direct](group_materi_plasti_mohr_coul_direct.md);
in every other group it stays 0.

## Syntax

```
materi_strain_plasti_mohr_coul
```

The record is written in the initialization part, before `end_initia`, and
takes no values. `group_materi_plasti_mohr_coul` and
`group_materi_plasti_mohr_coul_direct` do not require another
initialization record; the legacy `group_materi_plasti_mohrcoul` requires
`materi_strain_plasti` in the initialization part.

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
materi_strain_plasti_mohr_coul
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
group_materi_elasti_young 0  2.0
group_materi_memory 0  -total_linear
group_materi_plasti_mohr_coul 0  0.3 0.5 0.3
control_timestep 0  1. 1.
target_item 0 -node_dof 1 -sigxx
target_value 0 -1.76071 1.e-4
target_item 1 -node_dof 1 -eppmoxx
target_value 1 -0.119646 1.e-4
end_data
```

The compressed bar yields in the Mohr-Coulomb law with friction angle 0.3 and
cohesion 0.5, and the dedicated dof follows it: `eppmoxx` = `eppxx` =
-0.119646 at node 1.

## Output

Six dofs, `eppmoxx` to `eppmozz`, in the `node_dof` records; see
[node_dof_family](node_dof_family.md).

## Notes

- Without the initialization record the dof names do not exist; a target or a
  print on `eppmoxx` stops with `I do not know : -eppmoxx`.
- The nodal values are recovered from the integration points with the same
  weights as `materi_strain_plasti`, so in a group where the Mohr-Coulomb law
  is the only law the components equal `epp*` at every node.
- A group that holds no Mohr-Coulomb record leaves the dof at 0, even when
  another plastic law yields there.
- When several plastic laws share one group, for example Mohr-Coulomb with a
  tension cut-off, every active model's dof of this family receives the same
  plastic strain increment of the point; the strain is not split between the
  yield surfaces.

## Differences with the Professional version

No known differences. Row `STRAIN-PLASTI-MODEL-DOFS` of
[DIVERGENCES-PROFESSIONAL.md](../DIVERGENCES-PROFESSIONAL.md) records that this
record and its dof agree with the Professional in labels and values.

## See also

- [materi_strain_plasti_tension](materi_strain_plasti_tension.md)
- [materi_strain_plasti_druckprag](materi_strain_plasti_druckprag.md)
- [group_materi_plasti_mohr_coul](group_materi_plasti_mohr_coul.md)
- [group_materi_plasti_mohr_coul_direct](group_materi_plasti_mohr_coul_direct.md)

## History

Added with the per-model plastic strain records of the manual 4.41. The rule
that the dof is filled only in the groups of its model was completed under
C107 (2026-11-04).
