# materi_strain_plasti_camclay

Adds the plastic strain of the Cam clay law to the `node_dof` records under its own dof names.

**Status:** complete

## Description

`materi_strain_plasti_camclay` is an initialization record. It declares a
second plastic strain tensor in the nodal database, with the six dof names
`eppccxx`, `eppccxy`, `eppccxz`, `eppccyy`, `eppccyz` and `eppcczz`, so that
the plastic strain of the Cam clay law can be printed, plotted or compared
with the plastic strain of another law in the same model.

The tensor uses the six-component layout of `materi_strain_plasti`, component
by component. The dof is fed only in element groups that contain a Cam clay
law, `group_materi_plasti_camclay` or
[group_materi_plasti_camclay_incremental](group_materi_plasti_camclay_incremental.md);
in every other group it stays 0.

## Syntax

```
materi_strain_plasti_camclay
```

The record is written in the initialization part, before `end_initia`, and
takes no values. `materi_strain_plasti` must be in the same initialization
part, as the Cam clay group records require it. The law also needs the two
history variables of
[materi_plasti_camclay_history](materi_plasti_camclay_history.md), and their
initial values `cchis0` (void ratio) and `cchis1` (preconsolidation pressure)
must be set, for example with `control_reset_dof`.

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
materi_strain_plasti_camclay
materi_plasti_camclay_history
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
group_materi_memory 0  -updated_linear
group_materi_elasti_camclay_poisson 0  0.25
group_materi_plasti_camclay 0  1. 0.02 0.1
control_reset_dof 1 -sigxx -sigyy -sigzz
control_reset_value_constant 1 -100.
control_reset_dof 2 -cchis0
control_reset_value_constant 2 0.4840312069564
control_reset_dof 3 -cchis1
control_reset_value_constant 3 200.
control_timestep 10  0.01 0.1
target_item 0 -node_dof 1 -sigxx
target_value 0 -689. 1.e-2
target_item 1 -node_dof 1 -eppccxx
target_value 1 -0.0850978 1.e-5
end_data
```

The compressed bar yields in the Cam clay law and the dedicated dof follows it:
`eppccxx` = `eppxx` = -0.0850978 at node 1.

## Output

Six dofs, `eppccxx` to `eppcczz`, in the `node_dof` records; see
[node_dof_family](node_dof_family.md).

## Notes

- Without the initialization record the dof names do not exist; a target or a
  print on `eppccxx` stops with `I do not know : -eppccxx`.
- The nodal values are recovered from the integration points with the same
  weights as `materi_strain_plasti`, so in a group where the Cam clay law is
  the only law the components equal `epp*` at every node.
- A group that holds no Cam clay law leaves the dof at 0, even when another
  plastic law yields there.
- When several plastic laws share one group, every active model's dof of this
  family receives the same plastic strain increment of the point; the strain
  is not split between the yield surfaces.

## Differences with the Professional version

The Professional 02-08-2026 rejects this initialization (`Error in
initialisation part`) and adds no `eppcc*` dof. The GNU follows the manual and
adds them, filled as described above; row `STRAIN-PLASTI-MODEL-DOFS` of
[DIVERGENCES-PROFESSIONAL.md](../DIVERGENCES-PROFESSIONAL.md). The other
per-model records of the family (`mohr_coul`, `tension`, `vonmises`,
`hardsoil`, `cap`, `compression`, `diprisco`, `druckprag` and the bonded-soil
Cam clay one) agree with the Professional in labels and values.

## See also

- [materi_strain_plasti_mohr_coul](materi_strain_plasti_mohr_coul.md)
- [materi_strain_plasti_tension](materi_strain_plasti_tension.md)
- [materi_strain_plasti_vonmises](materi_strain_plasti_vonmises.md)
- [materi_plasti_camclay_history](materi_plasti_camclay_history.md)

## History

The record and its dof were added with the per-model plastic strain records of
the manual 4.34-4.43. The rule that the dof is filled only in the groups of
its model was completed under C107, and the `_camclay` acceptance was decided
in C108 (2026-11-04); the suite input is `materi_strain_plasti_model3`.
