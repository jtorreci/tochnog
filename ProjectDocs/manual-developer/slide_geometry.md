# slide_geometry (developer)

## Where

- `slide.cc` `slide()`: loops the active `SLIDE_GEOMETRY` indices and the
  slide nodes (geometry test on `NODE_START_REFINED`, or `NODE_SLIDE`
  membership) and calls `slide_spring()` when the index has
  `SLIDE_STIFFNESS` or `SLIDE_DAMPING`, else `slide_penalty_law()`.
- `slide_penalty_law()`: legacy GNU 2014 law, penalty on the normal
  velocity (`node_lhside += penalty*dtime`, `node_rhside -=
  penalty*v_n*dtime*n`), `SLIDE_PENALTY` default 1e15. Kept as the GNU
  rigid wall (owner 2026-12-22, C221, class C SLIDE-GEOMETRY-RIGID-WALL).
- `slide_spring()`: Professional spring law on the total displacement
  `u`: `dis` dofs, else `veli` dofs, else (C221) `NODE_SLIDE_DISPLACEMENT`
  (`version_all` 1, length `ndim`): `u = u(VERSION_NORMAL) + v_new*dtime`,
  written to `VERSION_NEW` every iteration, so the force `-kn*u.n` uses
  the current velocity iterate and the matrix term `kn*dtime` is
  consistent with it (the Professional is converged from the first step;
  the `veli` path lags one iteration, unchanged). Only when
  `slide_stiffness` is applied and `kn` or `kt` is nonzero.
- `tochnog.h`: `NODE_SLIDE_DISPLACEMENT` appended before `LAST_DUMMY`;
  `database.cc` registers it next to `NODE_SLIDE_FORCE`.

## Verification (C221, 2026-12-22)

Professional 02-08-2026 on omen, elastic die of sfnet `examp14` without
refinement (`.ai/c221` probes): `slide_stiffness 1 kn 0.` with kn 1e2 to
1e5 and dt 0.02 / 0.2 gives dt-independent velocities and stresses that
grow linearly with the steps (a spring on the accumulated displacement).
`slide_stiffness_fixed_mesh1` (kn 1e3): vely at (0.5, 0.5)
-7.8261e-3, sigyy at (2, 0.5) -4.9265 = the Professional.
The path does not test `mesh -fixed_in_space`: any model without
displacement dofs takes it. Lagrangian check (verifier advisory):
`slide_friction_cohesion1` without `materi_velocity_integrated` =
`slide_stiffness_no_displacement_dofs1`: node_slide_force 1 slot 1
-2.065482e-3 and post_node_result 10 slot 0 -9.770607e-3, the same as
with `veli` and as the Professional (both inert before C221).

## Pending

- The `veli` path (`materi_velocity_integrated`) uses the integrated
  velocity of the previous iteration and converges in a few steps; not
  changed (no Professional difference measured on converged steps).
