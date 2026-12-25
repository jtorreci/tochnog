# materi_strain_plasti_compression

Adds the plastic strain of the compression model to the `node_dof` records under its own dof names.

**Status:** complete

## Description

`materi_strain_plasti_compression` is an initialization record. It declares a
second plastic strain tensor in the nodal database, with the six dof names
`eppcoxx`, `eppcoxy`, `eppcoxz`, `eppcoyy`, `eppcoyz` and `eppcozz`, so that
the plastic strain of the compression model can be printed or plotted apart
from the plastic strain of the other laws of the model.

The tensor uses the six-component layout of `materi_strain_plasti`, component
by component. The dof is fed only in element groups that hold a compression
record, `group_materi_plasti_compression` or `group_materi_plasti_compression_direct`;
in every other group it stays 0. The direct record writes a plastic strain
too: `set_stress()` (`stress.cc`) derives the plastic strain increment from
the stress the cut removed, so a group with only
`group_materi_plasti_compression_direct` fills the dof while the cut acts and
leaves it at 0 while no cut occurs.

## Syntax

```
materi_strain_plasti_compression
```

The record is written in the initialization part, before `end_initia`, and
takes no values. `materi_strain_plasti` must be in the same initialization
part, as `group_materi_plasti_compression` requires it.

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
materi_strain_plasti_compression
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
group_materi_plasti_compression 0  1.
control_timestep 0  1. 1.
target_item 0 -node_dof 1 -sigxx
target_value 0 -1. 1.e-4
target_item 1 -node_dof 1 -eppcoxx
target_value 1 -0.5 1.e-4
end_data
```

The compressed bar stops at the compressive limit, `sigxx` -1, and the
dedicated dof holds the plastic strain: `eppcoxx` = `eppxx` = -0.5 at node 1.

## Output

Six dofs, `eppcoxx` to `eppcozz`, in the `node_dof` records; see
[node_dof_family](node_dof_family.md).

## Notes

- Without the initialization record the dof names do not exist; a target or a
  print on `eppcoxx` stops with `I do not know : -eppcoxx`.
- The nodal values are recovered from the integration points with the same
  weights as `materi_strain_plasti`, so in a group where the compression model
  is the only law the components equal `epp*` at every node.
- A group that holds no compression record leaves the dof at 0, even when
  another plastic law yields there.
- When several plastic laws share one group, every active model's dof of this
  family receives the same plastic strain increment of the point; the strain
  is not split between the yield surfaces.

## Differences with the Professional version

No known differences. Row `STRAIN-PLASTI-MODEL-DOFS` of
[DIVERGENCES-PROFESSIONAL.md](../DIVERGENCES-PROFESSIONAL.md) records that this
record and its dof agree with the Professional in labels and values.

## See also

- [materi_strain_plasti_cap](materi_strain_plasti_cap.md)
- [materi_strain_plasti_diprisco](materi_strain_plasti_diprisco.md)
- [node_dof_family](node_dof_family.md)

## History

Added with the per-model plastic strain records of the manual 4.36. The rule
that the dof is filled only in the groups of its model was completed under
C107 (2026-11-04).
