# materi_strain_plasti_vonmises

Adds the plastic strain of the von Mises law to the `node_dof` records under its own dof names.

**Status:** complete

## Description

`materi_strain_plasti_vonmises` is an initialization record. It declares a
second plastic strain tensor in the nodal database, with the six dof names
`eppvoxx`, `eppvoxy`, `eppvoxz`, `eppvoyy`, `eppvoyz` and `eppvozz`, so that
the plastic strain of the von Mises law can be printed or plotted apart from
the plastic strain of the other laws of the model.

The tensor uses the six-component layout of `materi_strain_plasti`, component
by component. The dof is fed only in element groups that contain
`group_materi_plasti_vonmises`; in every other group it stays 0.

## Syntax

```
materi_strain_plasti_vonmises
```

The record is written in the initialization part, before `end_initia`, and
takes no values. `materi_strain_plasti` must be in the same initialization
part, as the von Mises group record requires it.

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
materi_strain_plasti_vonmises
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
group_materi_plasti_vonmises 0  1.
control_timestep 0  1. 1.
target_item 0 -node_dof 1 -sigxx
target_value 0 -1.33333 1.e-4
target_item 1 -node_dof 1 -eppvoxx
target_value 1 -0.333337 1.e-3
end_data
```

The compressed bar yields in the von Mises law at a yield stress of 1, and the
dedicated dof follows it: `eppvoxx` = `eppxx` = -0.333337 at node 1.

## Output

Six dofs, `eppvoxx` to `eppvozz`, in the `node_dof` records; see
[node_dof_family](node_dof_family.md).

## Notes

- Without the initialization record the dof names do not exist; a target or a
  print on `eppvoxx` stops with `I do not know : -eppvoxx`.
- The nodal values are recovered from the integration points with the same
  weights as `materi_strain_plasti`, so in a group where the von Mises law is
  the only law the components equal `epp*` at every node.
- A group that holds no von Mises record leaves the dof at 0, even when
  another plastic law yields there.
- When several plastic laws share one group, every active model's dof of this
  family receives the same plastic strain increment of the point; the strain
  is not split between the yield surfaces.
- The von Mises flow direction is computed numerically, with a difference step
  that matches the Professional 02-08-2026. As a side effect the plastic
  strain is not exactly volume preserving under a high mean stress (in
  confined compression its trace is about 0.2 % of its size) and the result
  depends slightly on the orientation of the axes: the same isochoric path in
  the axes frame and rotated 45 degrees gives a mean stress of 399.764 and
  400.010 (exact 400) in both programs to all printed digits. Nothing in the
  input selects this difference step.

## Differences with the Professional version

No known differences. Row `STRAIN-PLASTI-MODEL-DOFS` of
[DIVERGENCES-PROFESSIONAL.md](../DIVERGENCES-PROFESSIONAL.md) records that this
record and its dof agree with the Professional in labels and values; the
difference step of the flow direction was aligned with the Professional under
`C181`.

## See also

- [materi_strain_plasti_mohr_coul](materi_strain_plasti_mohr_coul.md)
- [materi_strain_plasti_druckprag](materi_strain_plasti_druckprag.md)
- [node_dof_family](node_dof_family.md)

## History

Added with the per-model plastic strain records of the manual 4.43. The rule
that the dof is filled only in the groups of its model was completed under
C107 (2026-11-04); the flow direction step was aligned with the Professional
under C181 (2026-12-06), and the frame dependence of the result is recorded
in BACKLOG C198.
