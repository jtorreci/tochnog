# materi_plasti_hardsoil_history

## Description

`materi_plasti_hardsoil_history` (manual Professional 4.22) adds the
history variable **abs(p)** (the maximum pressure history) of the
Hardening-Soil model to the `node_dof` records. It is the switch of the
elastic law between first loading (`E50`) and unloading/reloading
(`Eur`): while the current |p| is the new maximum the material is on
first loading, when |p| drops below the maximum (by more than 0.1 %
in the step, since 2026-12-19, BACKLOG C208; 1e-10 relative before) it
is unloading. The value is the largest |p| of the computed stress.

This is the same concept as `materi_stress_pressure_history` (manual
4.50), but each record has its own dof: `hshis` (Professional name,
since 2026-12-08; before `sph`) for this record, `sph` for
`materi_stress_pressure_history`. Both hold the running maximum of |p|.
The hardsoil loading/unloading switch reads `hshis`, so it needs this
record. Declaring both records keeps both dofs (2026-12-08, BACKLOG
C171; before, the first-declared dof was never updated). Test:
`validation-suite/test-2026/hardsoil_stress_pressure_history_both1.dat`.

`hshis` is a state of the integration points (since 2026-12-18, as in the
Professional 02-08-2026): it grows only in a hardsoil material, a group
with `group_materi_elasti_hardsoil`. In other elements it keeps its value,
so a node shared by a hardsoil and an elastic element gets about the mean
of the two (test `hardsoil_history_non_hardsoil1`). Before, the GNU wrote the
maximum |p| at every node with a stress.

## Differences with the Professional version

- None known for `hshis` itself since 2026-12-18 (before: class B row
  HSHIS-NON-HARDSOIL). At a node shared with a non-hardsoil element both
  programs give the mean of the adjacent elements, in 2D and 3D, since
  2026-12-19 (before: class B row HSHIS-SHARED-NODE; the GNU read the
  hardsoil plastic strain interpolated from the nodes, so the hardsoil
  element took the zero plastic strain of its elastic neighbour). With
  `m` > 0 the hardsoil values still differ by the stiffness base (class D
  HARDSOIL-STIFF-BASE), and in 3D with an intermediate principal stress
  near an isotropic start by the flow of the hardening (class A
  C210-HARDSOIL-INTERMEDIATE). After `control_restart` the shared node is
  the mean as well since 2026-12-20 (BACKLOG C211; before it ended 22
  above the mean, the Professional gave the mean).

## Uso

In the initialization part:

```
materi_plasti_hardsoil_history
```

## Parámetros

None (switch-only initialization).

## Validation

- `mhardsoil_elast` / `mhardsoil_elast2`: during first loading the hshis
  dof tracks the growing |p| (`0.0732` / `0.0538` EXACT, the running
  maximum over the stress dofs).
- `mhardsoil_unload`: the hshis dof stays at the peak `0.3333` while
  unloading (the maximum is kept) and the unloading branch (`Eur`)
  engages exactly at the first unloading step.
