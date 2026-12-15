# plasti_flow_direction (developer)

## Where

- `plasti_rule()` in `plasti.cc`, task `GET_FLOW_RULE_GRAD`: central
  differences of the flow function over the 9 stress components into `dir`,
  then (C195, 2026-12-15) `dir[ij] = dir[ji] = (dir[ij]+dir[ji])/2`.
  `stress.cc` normalizes `plasti_dir` after the call (rate-independent
  return); `mohr_coul_edge_dir()` still overrides it at a Mohr-Coulomb edge.
- `Camclay_incremental::give_matrix()` in `plasti_i.cc`: the same
  symmetrization of the numerical `df` (and so of `dg`).

## Why

`C_matrix()` (`elasti.cc`) sets C0101 = 2G and C0110 = 0: it is right for
symmetric tensors only. The laws that compute q with
`3*(s01^2 + s02^2 + s12^2)` (camclay, gencam_bonded, cap, hardsoil in
`plasti.cc`; camclay_incremental in `plasti_i.cc`) gave a gradient 6 s01 in
component 01 and 0 in 10. C:dir then doubled the plastic shear, and the
consistency product df:C:dg doubled its shear part. For laws whose flow
function uses all 9 components symmetrically the change is round-off only.

## Verification

- Professional 02-08-2026 is frame-independent on the rotated isochoric
  path (p / q 230.07 to 230.20 / 107.13 to 107.26); the GNU now gives
  230.373 / 107.566 in every frame (before 250.9 / 77.2 rotated).
  `camclay_incremental`: 229.974 / 108.332 in every frame, own integration
  of the model 229.97 / 108.33.
- Tests `camclay_frame_rotation1`, `camclay_incremental_frame_rotation1`.
- Changed references: `group_materi_plasti_bounda_hardsoil1` (2e-4),
  `camclay_incremental_threads1` (processors 4 = processors 1 again),
  `camclay_incremental_usematrix1` (within 0.001 of the run without the
  matrix and 30 iterations).

## Pending

- The convention C0110 = 0 of `C_matrix()` stays: every tensor contracted
  with it must be symmetric.
