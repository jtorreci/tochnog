# dof_element_dof

## Description

Print-only record (manual Professional 6.409):

```
dof_element_dof dof_per_element_0 dof_per_element_1 ...
```

One value per dof, in `dof_label` order: `-yes` when the dof is by default
calculated per element (non-continuous field, remembered in the element
integration points, `element_intpnt_dof`), `-no` when it is a continuous
(nodal) field. It is written to the database after the input; it is not an
input record.

The `-yes` dofs are the integration-point states of the material update:
`materi_stress`, `materi_strain_elasti`, `materi_strain_plasti`,
`materi_strain_total`, `materi_strain_intergranular`, the history variables
(`materi_history_variables`, cam-clay and hypoplastic history),
`materi_plasti_kappa`, `materi_plasti_kappa_shear`, the cap history,
`materi_damage`, `materi_plasti_rho`, `materi_maxwell_stress`, the
softening variables, `materi_plasti_f` and `materi_work`. Every other dof
(velocity, displacement, temperature, pressure, void fraction, ...) is `-no`.

The record shows the default classification: `global_element_dof_apply -no`
(elements use the averaged nodal values) does not change it.

## Why it is useful

It tells which `node_dof` values are averages of element values and which
ones are solved or integrated in the nodes, which matters when reading the
`element_intpnt_dof` / `element_dof` records.

## Example

`validation-suite/test-2026/dof_element_dof1.dat` (quad4 with velocity,
displacement, total strain, stress, kappa and temperature):

```
dof_label   -velx -vely -disx -disy -eptxx -eptxy -eptxz -eptyy -eptyz -eptzz -sigxx -sigxy -sigxz -sigyy -sigyz -sigzz -kap -temp
dof_element_dof   -no -no -no -no -yes -yes -yes -yes -yes -yes -yes -yes -yes -yes -yes -yes -yes -no
```

Same list as the Professional 02-08-2026. `dof_element_dof2.dat` gives the
same record with `global_element_dof_apply -no`.

## Differences with the Professional version

- `materi_plasti_f` and `materi_work`: `-yes` as in the Professional since
  2026-11-25 (DOF-ELEMENT-DOF-SET, owner). They are now remembered in the
  integration points and recovered to the nodes like kappa and damage, so
  their values equal the Professional too (test
  `test-2026/materi_work_f_intpnt1`). Before, the integration points held
  the node values of the previous iteration interpolated back. Models with
  a nonlocal yield function (`materi_plasti_f_nonlocal`) use the nodal f,
  so their results changed slightly with this fix (examp19: sigxx at the
  post point 0.1121 -> 0.1155, accepted by the owner; test
  `test-2026/materi_plasti_f_nonlocal_recovery1`).
- `materi_void_fraction`: `-yes` in the Professional, `-no` in the GNU,
  which evolves the void at the nodes. The Professional loses the start
  void fraction (Gurson then behaves as von Mises), so the GNU keeps its
  form (DIVERGENCES class D VOID-START-LOST, 2026-12-06). The other
  non-principal dofs (`groundflow_velocity`, `groundflow_saturation`) are
  `-no` in both programs.
