# materi_plasti_diprisco_history

## Description

`materi_plasti_diprisco_history number_of_history_variables` (manual
Professional 4.18) adds the history variables of the di Prisco
plasticity models to the `node_dof` records. It is the per-model name
of [`materi_history_variables`](materi_history_variables.md): the same
mechanism, the same shared history dof. When the record is declared
with the di Prisco alias the dofs are named `dipriscohis0 ..
dipriscohisN-1` (Professional node_dof naming, manual 4.18); declared
as plain `materi_history_variables` they keep the generic `hisv0 ..`
basenames. The manual prescribes:

- `materi_plasti_diprisco_history 11` for
  `group_materi_plasti_diprisco` (the chi tensor 9 values + beta + rc);
- `materi_plasti_diprisco_history 12` for
  `group_materi_plasti_diprisco_density` (adds the relative density).

## Uso

In the initialization part:

```
materi_plasti_diprisco_history 11
```

The initial history values are given via `node_dof` (e.g. for a
normally consolidated sand: chi = delta_ij/sqrt(3), beta = 0.0001 and
rc = sqrt(3) times the mean pressure).

## Parámetros

| # | Meaning |
|---|---------|
| number_of_history_variables | number of history variables (11 for diprisco, 12 for diprisco_density) |

## Validation

- `mdiprisco_hist` (diprisc1 rig with the alias initia instead of
  `materi_history_variables 11`): the target `dipriscohis10 = -152.795`
  matches diprisc1 EXACTLY (same physics, same history dof).
- `mstrain_diprisco` also uses the alias and keeps the diprisco
  history target `dipriscohis10 = -152.795`.

## Initial history (2026-12-08, BACKLOG C166)

The di Prisco history tensor chi (`dipriscohis0` .. `dipriscohis8`) must
be initialised, for example with `control_reset_dof` /
`control_reset_value_constant` as in the Professional `other/diprisc1`
(0.57735 on the diagonal). A zero tensor stops the run with
`Error, illegal history variables for GROUP_MATERI_PLASTI_DIPRISCO`, the
Professional message. Test:
`validation-suite/test-2026/diprisco_history_zero_error1.dat`.

