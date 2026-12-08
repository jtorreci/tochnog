# materi_plasti_hardsoil_history

## Description

`materi_plasti_hardsoil_history` (manual Professional 4.22) adds the
history variable **abs(p)** (the maximum pressure history) of the
Hardening-Soil model to the `node_dof` records. It is the switch of the
elastic law between first loading (`E50`) and unloading/reloading
(`Eur`): while the current |p| is the new maximum the material is on
first loading, when |p| drops below the maximum (by more than 1e-10
relative, since 2026-12-08) it is unloading.

This is the same concept as `materi_stress_pressure_history` (manual
4.50), but each record has its own dof: `hshis` (Professional name,
since 2026-12-08; before `sph`) for this record, `sph` for
`materi_stress_pressure_history`. Both hold the running maximum of |p|.
The hardsoil loading/unloading switch reads `hshis`, so it needs this
record. Declaring both records keeps both dofs (2026-12-08, BACKLOG
C171; before, the first-declared dof was never updated). Test:
`validation-suite/test-2026/hardsoil_stress_pressure_history_both1.dat`.

## Differences with the Professional version

- The GNU updates `hshis` at every node with a stress; the Professional
  02-08-2026 only inside a hardsoil material (an elastic model with both
  records: GNU hshis 1.0167, Professional 0). Class B row
  HSHIS-NON-HARDSOIL.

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
