# plasti_flow_direction

How the plastic flow direction is obtained for the plasticity laws that have no analytic flow rule.

**Status:** complete

## Description

In a plastic return the stress moves along the gradient of the flow function with respect to the stress. Several
plasticity laws of this program have an analytic gradient; for the others, among them
`group_materi_plasti_camclay`, `group_materi_plasti_gencam_bonded` and `group_materi_plasti_cap`, the program
differentiates the flow function numerically with central differences.

The page describes that numerical step. It has no input record of its own: every law that needs it takes it
automatically, with the stiffness data of the model.

Because the stress tensor is symmetric, the flow direction is the symmetric part of the derivative. The
plasticity is driven by six independent stress components, and a law that reads only one of the two shear slots of
a pair would otherwise produce an unsymmetric direction, which the symmetric elasticity tensor doubles.

## Syntax

No record is read. The behaviour belongs to the plasticity laws that have no analytic flow direction, for example:

```
group_materi_plasti_camclay 0 1 0.02 0.1
```

## Parameters

| Parameter | Meaning |
|---|---|
| (none) | The numerical step has no input parameter. Its relative size is fixed in the code, 1.e-5 of the stress norm. |

## Example

```tochnog
echo -no
number_of_space_dimensions 2
materi_velocity
materi_strain_total
materi_strain_plasti
materi_plasti_camclay_history
materi_stress
end_initia
node 1  0 0
node 2  1 0
node 3  0 1
node 4  1 1
element 1  -quad4 1 2 3 4
geometry_line 1  0. 0. 1. 0. 0.01
geometry_line 2  0. 1. 1. 1. 0.01
geometry_line 3  0. 0. 0. 1. 0.01
geometry_line 4  1. 0. 1. 1. 0.01
bounda_dof 0  -geometry_line 1 -velx
bounda_dof 1  -geometry_line 2 -velx
bounda_time 1  0. 0.02 1. 0.02
bounda_dof 2  -geometry_line 3 -vely
bounda_dof 3  -geometry_line 4 -vely
group_type 0  -materi
group_materi_memory 0  -updated_linear
group_materi_elasti_camclay_poisson 0  0.25
group_materi_plasti_camclay 0  1 0.02 0.1
control_reset_dof 1  -sigxx -sigyy -sigzz
control_reset_value_constant 1  -100
control_reset_dof 2  -cchis0
control_reset_value_constant 2  0.4840312069564
control_reset_dof 3  -cchis1
control_reset_value_constant 3  200
control_timestep 10  0.001 0.02
target_item 0  -node_dof 4 -sigxy
target_value 0  1.78084 1.e-3
end_data
```

A Cam clay element, initialized at p = p0/2 = 100 with p0 = 200, is sheared by a prescribed shear strain. It
yields, so the plastic return uses the numerical flow direction of the Cam clay flow function; the target fixes
the resulting shear stress `sigxy` at node 4.

## Notes

- The central difference is taken component by component over the nine components of the stress, with a step of
  `1.e-5 * ||stress||` for most laws, `1.e-2 * ||stress||` for von Mises and for the di Prisco law.
- The derivative is then symmetrized: `d[i][j] = d[j][i] = (d[i][j] + d[j][i]) / 2`.
- Some laws replace the numerical direction by an analytic one: the Mohr-Coulomb edge direction, the
  Drucker-Prager apex, the multi-surface corner returns, and the hardening-soil law, which uses its mobilized
  dilatancy angle.
- Results that contain no shear stress are unchanged by the symmetrization; with shear stresses the results of the
  laws that read only the upper shear components change.

## Differences with the Professional version

No known differences in the treatment of the flow direction: the symmetrized direction gives the same
frame-independent response as the Professional binary on a rotated Cam clay element, with a residual of a few
tenths of a percent that belongs to the return algorithm, not to the direction.

## See also

- [materi_strain_plasti_camclay](materi_strain_plasti_camclay.md)
- [materi_strain_plasti_cap](materi_strain_plasti_cap.md)
- [group_materi_plasti_camclay_incremental](group_materi_plasti_camclay_incremental.md)
- [group_materi_plasti_hardsoil](group_materi_plasti_hardsoil.md)

## History

- Since 2026-12-15 the flow direction is the symmetric part of the numerical gradient (task C195); before, the
  plastic shear flow of laws that read only the upper shear components was twice too large and the result depended
  on the orientation of the axes.
