# node_rhside (reported recovered components, C182)

## Where implemented

- `post.cc` `node_rhside_recovered_absolute()`, called from `top.cc` at
  the end of a step, after `node_dof_empty_apply()` / `dof_limit_apply()`
  and before the print.

## Implementation details

- The GNU recovers the strain tensors (`materi_strain_total`, `_elasti`,
  `_plasti`, the per-model `materi_strain_plasti_<model>`),
  `materi_plasti_f` and `materi_work` with the incremental lumped form:
  `materi.cc` assembles `volume * w * inc / dt`, `general.cc` the inertia
  term `- volume * w * (new - past) / dt`, so the stored `NODE_RHSIDE`
  slot is the residual of the update (about 0 when converged).
- The stress (`stress_recovery_absolute`) and kappa (K15) are recovered
  absolutely: their slot is the numerator `sum volume * w * value`, with
  `NODE_LHSIDE` the denominator `sum volume * w` (the number of adjacent
  elements with the per-element least-squares fit).
- The Professional 02-08-2026 reports the absolute numerator for all of
  them (2x2 quad4 probes, elastic and von Mises, scratch `c182`:
  `node_rhside = node_lhside * node_dof`, `node_lhside` = number of
  elements). The function sets each incrementally recovered slot to
  `node_dof (VERSION_NEW) * NODE_LHSIDE[stress slot]`, the numerator an
  absolute recovery with the stress weights would assemble.
- Only reported values change: `bounda_time_until_force`
  (`NODE_RHSIDE_PREVIOUS`) and `post_node_rhside_ratio` read principal
  dofs only, and the next step reassembles `NODE_RHSIDE` from zero.
- Kappa is left alone: its slot is already the unclamped numerator
  (Professional node 2 of the von Mises probe: rhside -8.6e-4 with
  node_dof 0).

## Hardcoded data / pending

- Requires `materi_stress` (the stress slot of `NODE_LHSIDE` is the
  denominator); without it the slots keep the incremental residual.
- Not measured on the Professional: `materi_damage`, `materi_plasti_rho`,
  `materi_maxwell_stress`, `materi_plasti_kappa_shear` and the other
  incrementally recovered history dofs (left unchanged).
- `NODE_LHSIDE` is not printed (`external = 0`); the Professional prints
  it (BACKLOG C184).

## Verification

Test `test-2026/node_rhside_recovered1` (2x2 quad4, von Mises; targets
are the Professional values at nodes 2 and 5; RED old binary). The B6
probe (`ho_mech3` 4x4 cut, `post_node -node_rhside -sum -object`) now
equals the Professional in every component (eptxx -1.97723201902e-3,
eptyy -3.17561385261e-2).
