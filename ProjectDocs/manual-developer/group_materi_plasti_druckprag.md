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
for a viscoplastic return, with `group_materi_membrane`
(the zero normal stresses exclude the apex), and with Lade elasticity, where `C` follows the
stress.

## Corners with other laws, and plane stress (C205, C206)

`multi_surface_dir()` (stress.cc, shared with the tension law) handles a group
that has Drucker-Prager together with `group_materi_plasti_mohr_coul`,
`_mohr_coul_hardening_softening` or `group_materi_plasti_tension`. Sets of 1 to
3 planes are tried first, then the cone with 0, 1 or 2 planes, then the lowest
apex. The cone is not linear: `cone_corner_return()` solves the implicit
equations

    s_new = s - D ( g_0 n(s_new) + sum g_j b_j ), cone = 0, planes = 0

with Newton iterations in the principal space (at most 50; at most 6 unknowns,
`corner_linear_solve()`), from the trial stress. When no set has a solution
that way (a plane nearly parallel to the cone), `cone_corner_starts()` gives
the points where the return can end: roots along the intersection curve of the
cone and one plane (`N_CORNER_SCAN` 360 intervals), or the two points of the
cone and two planes. Without this step such a stress went to the apex.
A tension limit less than `EPS_CORNER_APEX` (1e-5, relative) below the lowest
apex is itself the return point when no set has a solution; the governing law
is then the tension law, the one with f = 0 there (the driver checks f).
The cone is left out with `_tensionlimit` or
`_tensioncutoff`.

With `group_materi_membrane` all returns use `membrane_condensed_stiffness()`,
the stiffness with the zero normal stresses eliminated. A group whose only law
is Drucker-Prager keeps the usual return: it is then first order in the time
step and equal to the Professional (as von Mises, C69). With a second law the
cone alone is also solved implicitly: the first-order state could violate the
second law and start a wrong sequence.

`1/compressibility` is added to the stiffness of all these returns.

## Assumptions and pending work

- Step 3 neglects the shear terms of `C` in the principal axes: exact for
  isotropic elasticity, as for Mohr-Coulomb.
- Hyperelasticity: `C` is the tangent of the trial, so the line misses the
  apex by an amount that falls with the step size.
- `_tensioncutoff` and `_tensionlimit` are read at index 0, not per group.
- `plasti_f_tolerance()` keeps the absolute 1e-6 for this law. At stresses of
  1e9 the round-off of f is near it and the iteration cap can be reached with
  a correct stress.
