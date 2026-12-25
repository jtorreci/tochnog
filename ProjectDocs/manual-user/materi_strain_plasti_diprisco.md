# materi_strain_plasti_diprisco

Adds the plastic strain of the di Prisco model to the `node_dof` records under its own dof names.

**Status:** complete

## Description

`materi_strain_plasti_diprisco` is an initialization record. It declares a
second plastic strain tensor in the nodal database, with the six dof names
`eppdixx`, `eppdixy`, `eppdixz`, `eppdiyy`, `eppdiyz` and `eppdizz`, so that
the plastic strain of the di Prisco law can be printed or plotted apart from
the plastic strain of the other laws of the model.

The tensor uses the six-component layout of `materi_strain_plasti`, component
by component. The dof is fed only in element groups that contain the di Prisco
law, `group_materi_plasti_diprisco` or
[group_materi_plasti_diprisco_density](group_materi_plasti_diprisco_density.md);
in every other group it stays 0.

## Syntax

```
materi_strain_plasti_diprisco
```

The record is written in the initialization part, before `end_initia`, and
takes no values. `materi_strain_plasti` must be in the same initialization
part, as the di Prisco group records require it, and the law needs the history
variables of
[materi_plasti_diprisco_history](materi_plasti_diprisco_history.md) with
`11` values (`12` with the density record).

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
materi_strain_plasti_diprisco
materi_stress
materi_plasti_diprisco_history 11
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
group_materi_elasti_lade 0  1028. 0.25 0.28
group_materi_plasti_diprisco 0  3.62 0.5 0.0049 18. 10. 0.253 0.1184 -0.2585 -0.1178 1.1
control_reset_dof 1 -sigxx -sigyy -sigzz
control_reset_value_constant 1 -100.
control_reset_dof 2 -dipriscohis0 -dipriscohis4 -dipriscohis8
control_reset_value_constant 2 0.57735
control_reset_dof 3 -dipriscohis9
control_reset_value_constant 3 0.0001
control_reset_dof 4 -dipriscohis10
control_reset_value_constant 4 -173.205
control_timestep 10  0.00005 0.0005
target_item 0 -node_dof 1 -sigxx
target_value 0 -111.329 1.e-3
target_item 1 -node_dof 1 -eppdixx
target_value 1 -0.000284213 1.e-7
end_data
```

The bar starts from an isotropic pressure of 100, with the initial history
state of the di Prisco test (`dipriscohis0`, `dipriscohis4` and `dipriscohis8`
set to 0.57735, `dipriscohis9` to 0.0001 and `dipriscohis10` to -173.205) and
the loose material data. The compressed step yields in the di Prisco law and
the dedicated dof follows it: `eppdixx` = `eppxx` = -0.000284213 at node 1.

## Output

Six dofs, `eppdixx` to `eppdizz`, in the `node_dof` records; see
[node_dof_family](node_dof_family.md).

## Notes

- Without the initialization record the dof names do not exist; a target or a
  print on `eppdixx` stops with `I do not know : -eppdixx`.
- The record takes no values; the ten (or twenty, with the density record)
  material values belong to the group record, not to this one.
- The nodal values are recovered from the integration points with the same
  weights as `materi_strain_plasti`, so in a group where the di Prisco law is
  the only law the components equal `epp*` at every node.
- A group that holds no di Prisco law leaves the dof at 0, even when another
  plastic law yields there.
- When several plastic laws share one group, every active model's dof of this
  family receives the same plastic strain increment of the point; the strain
  is not split between the yield surfaces.
- With a large step the local return of the law may reach the iteration cap;
  the program then warns that the stress can be off the yield surface. A
  smaller time step removes the warning.

## Differences with the Professional version

No known differences for this record and its dof (row
`STRAIN-PLASTI-MODEL-DOFS` of
[DIVERGENCES-PROFESSIONAL.md](../DIVERGENCES-PROFESSIONAL.md)). The di Prisco
law itself: the plain plasticity path is measured equal to the Professional
02-08-2026 within the tolerance of the return, and the density record
interpolates the loose and dense data as the manual describes where the
Professional uses the first, loose set only (row `DIPRISCO-DENSITY` of the
same file).

## See also

- [materi_strain_plasti_cap](materi_strain_plasti_cap.md)
- [materi_plasti_diprisco_history](materi_plasti_diprisco_history.md)
- [group_materi_plasti_diprisco_density](group_materi_plasti_diprisco_density.md)

## History

Added with the per-model plastic strain records of the manual 4.37. The rule
that the dof is filled only in the groups of its model was completed under
C107 (2026-11-04); the plain di Prisco path was brought to the Professional
under C119 (2026-12-13).
