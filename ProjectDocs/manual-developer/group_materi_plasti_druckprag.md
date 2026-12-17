# group_materi_plasti_druckprag (developer)

## Where

- Yield and flow value: `plasti_rule()` in `plasti.cc`, with the options
  `_tensioncutoff` (separate type `GROUP_MATERI_PLASTI_DRUCKPRAG_APEX`) and
  `_tensionlimit`.
- Apex return: `druckprag_apex_dir()` in `stress.cc`, called by `set_stress()`
  in the first plastic iteration (C204, 2026-12-17).

## The defect (C204)

The driver returns along one fixed direction, the central-difference gradient
of the flow value. Beyond the apex that line reaches `sig_eq = 0` before
`f = 0`. Then, depending on round-off, the driver

- restarted up to the iteration cap (always for `phi_flow` 0, whose direction
  cannot lower the mean stress), or
- found `f = 0` further down the cone, a compressive stress, and accepted it.

The C201 note "Drucker-Prager + Mohr-Coulomb reach the cap" was this defect;
Mohr-Coulomb is not needed for it.

## The return

In the principal space, with `D_ij = C_iijj` plus `1/compressibility`:

1. Flow direction `n = alpha_flow + s/(2 sig_eq)`, multiplier
   `g = f / (a . D n)`.
2. If `(s - g D n) . s >= 0` the deviator keeps its sign: the return ends on
   the cone and the generic direction is kept.
3. Otherwise the direction is `D^-1 (sig - apex)`, from `mohr_coul_apex_dir()`
   (shared with C188). f is linear on this line, so the secant of the driver
   reaches the apex directly.

Not used with `_tensionlimit -yes` (no apex), for the `_tensioncutoff` type,
for a viscoplastic return, with `group_materi_membrane` (the zero normal
stresses exclude the apex; the 3D test would leave a wrong plastic strain), and
with Lade elasticity, where `C` follows the
stress.

## Assumptions and pending work

- Step 3 neglects the shear terms of `C` in the principal axes: exact for
  isotropic elasticity, as for Mohr-Coulomb.
- Hyperelasticity: `C` is the tangent of the trial, so the line misses the
  apex by an amount that falls with the step size.
- Corner with Mohr-Coulomb: one law at a time, BACKLOG C205.
- `_tensioncutoff` and `_tensionlimit` are read at index 0, not per group.
- `plasti_f_tolerance()` keeps the absolute 1e-6 for this law. At stresses of
  1e9 the round-off of f is near it and the iteration cap can be reached with
  a correct stress.
