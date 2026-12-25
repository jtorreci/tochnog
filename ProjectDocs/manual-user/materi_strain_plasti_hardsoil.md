# materi_strain_plasti_hardsoil

Adds the plastic strain of the hardening-soil model to the `node_dof` records under its own dof names.

**Status:** complete

## Description

`materi_strain_plasti_hardsoil` is an initialization record. It declares a
second plastic strain tensor in the nodal database, with the six dof names
`epphaxx`, `epphaxy`, `epphaxz`, `epphayy`, `epphayz` and `epphazz`, so that
the plastic strain of the hardening-soil model can be printed or plotted apart
from the plastic strain of the other laws of the model.

The tensor uses the six-component layout of `materi_strain_plasti`, component
by component. The dof is fed only in element groups that contain
[group_materi_plasti_hardsoil](group_materi_plasti_hardsoil.md); in every
other group it stays 0.

Unlike the other records of this family, the hardening-soil law needs this
initialization whether or not the strain is printed: the model reads the
plastic strain to form its hardening variable gamma_p.

## Syntax

```
materi_strain_plasti_hardsoil
```

The record is written in the initialization part, before `end_initia`, and
takes no values. The data check of
[group_materi_plasti_hardsoil](group_materi_plasti_hardsoil.md) requires
`materi_stress`, `materi_velocity`, this record and the history dof of
[materi_plasti_hardsoil_history](materi_plasti_hardsoil_history.md) in the
initialization part; `materi_strain_plasti` is not required.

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
materi_strain_plasti_hardsoil
materi_plasti_hardsoil_history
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
group_materi_elasti_hardsoil 0  1000. 100. 0.3 0. 1500. 100. 0.3
group_materi_plasti_hardsoil 0  0.523599 10. 0. 0.9
control_timestep 0  0.1 1.
target_item 0 -node_dof 1 -sigxx
target_value 0 -1241.53 1.e-2
target_item 1 -node_dof 1 -epphaxx
target_value 1 -0.136009 1.e-5
end_data
```

The compressed bar yields in the hardening-soil law with a friction angle of
0.523599, cohesion 10 and failure ratio 0.9, and the dedicated dof follows it:
`epphaxx` = `eppxx` = -0.136009 at node 1.

## Output

Six dofs, `epphaxx` to `epphazz`, in the `node_dof` records; see
[node_dof_family](node_dof_family.md).

## Notes

- Without the initialization record the dof names do not exist; a target or a
  print on `epphaxx` stops with `I do not know : -epphaxx`. The group record
  also refuses to run without it.
- The hardening-soil law reads this plastic strain at the start of each step,
  so the state is kept at the integration points, as the stress is; the nodal
  values are its recovery. An element of hardsoil next to an element of another
  material keeps its own plastic strain at the shared nodes, and the nodal
  output there is the mean of the adjacent elements.
- A group that holds no hardsoil record leaves the dof at 0.
- When several plastic laws share one group, every active model's dof of this
  family receives the same plastic strain increment of the point; the strain
  is not split between the yield surfaces.

## Differences with the Professional version

- Row `C210-HARDSOIL-INTERMEDIATE` of
  [DIVERGENCES-PROFESSIONAL.md](../DIVERGENCES-PROFESSIONAL.md): in a 3D state
  with an intermediate principal stress the plastic strain of the GNU flows
  only in the major-minor plane, so `epphazz` stays at 3.5e-6 where the
  Professional gives 7.3e-5 (a two-element hex8 probe with a fixed
  z face). The labels and the values of the dof itself are as the
  Professional (row `STRAIN-PLASTI-MODEL-DOFS`).

## See also

- [materi_strain_plasti_cap](materi_strain_plasti_cap.md)
- [materi_plasti_hardsoil_history](materi_plasti_hardsoil_history.md)
- [group_materi_plasti_hardsoil](group_materi_plasti_hardsoil.md)

## History

Added with the per-model plastic strain records of the manual 4.40. The rule
that the dof is filled only in the groups of its model was completed under
C107 (2026-11-04); the integration-point state of the strain was aligned with
the Professional under HSHIS-SHARED-NODE (2026-12-19).
