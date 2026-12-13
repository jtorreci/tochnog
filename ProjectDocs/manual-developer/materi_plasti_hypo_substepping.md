# materi_plasti_hypo_substepping

## Files and functions

- `database.cc`: `MATERI_PLASTI_HYPO_SUBSTEPPING` (F5 T3 C1, INTEGER,
  length 1, class MATERI, `no_index`), next to the existing
  `CONTROL_MATERI_PLASTI_HYPO_SUBSTEPPING` (registered since the GNU 2014
  but never read before F5 T3 C1). Enum appended in `tochnog.h` /
  `tochnog-mod.h` (F5 T3 C1 block).
- `hypoplas.cc`, `hypoplasticity()`: sets the thread-local
  `hypo_substepping_off` with `materi_apply_gate_off(
  MATERI_PLASTI_HYPO_SUBSTEPPING, CONTROL_MATERI_PLASTI_HYPO_SUBSTEPPING )`
  (`general.cc`: the control record of ICONTROL wins over the global one).
- `hypo.c`, `hypo_()`: step-doubling error control (since 2026-12-13,
  feature `hypo-step-doubling`, BACKLOG C115). The Professional 02-08-2026
  scheme:
  - the trial substep `sd_h` starts at the whole time step;
  - `sd_phase` 0 takes one Euler step `sd_h` from the saved state, phases 1
    and 2 take two Euler steps `sd_h/2`;
  - the two-step result is accepted when ||s2 - s1|| <= `HYPO_STEP_DOUBLING_TOL`
    (1e-3) ||s2||, otherwise `sd_h` is halved and the substep restarts;
  - `sd_h` never grows again within the step.

  With `hypo_substepping_off` (or the nonlocal ||D||^2 search) one Euler
  step per substep is taken. The halving after a failed `sigma_()` stays in
  both modes. `his[2]` (`hyhis1`) stores `sd_h`, as the Professional.
- `hypo.c`, `sigma_()`: the void ratio is e = e0 + (1 + e0) eps_vol, with
  e0 the void ratio at the start of the time step and eps_vol the trace of
  the whole strain increment of the step (`hypo_step_e0`,
  `hypo_step_inc`, set by `hypo_()`). Every substep therefore uses and
  stores the end-of-step void ratio, as the Professional. With
  `group_materi_plasti_hypo_void_ratio_linear -no` the determinant of
  I + the whole step increment is used.

## Implementation details

- The flags live in `hypo.c` as `__thread` C globals and are declared
  `extern "C" __thread` in `hypoplas.cc`: the element loop runs in
  parallel, so a plain global would race.
- The Masin laws (basic, clay, clay visco) run through `hypo_` with the
  same scheme since 2026-12-13 and honour the switch (see
  `group_materi_plasti_hypo_masin`), clay with structure too since T10;
  `visco_jm` (no Professional record) keeps its kernel.

## Verification

Professional 02-08-2026 probes on its `other/hypo1`: default -862.9291,
`-no` -863.7163, `control ... 20 -no` -863.7163, global `-no` + control
`-yes` -862.9291. Tests `materi_plasti_hypo_substepping1`, `_2`.

Step doubling (2026-12-13, BACKLOG C115, scratch probes c115v / c115f /
c115o):
- One-step probes at 46 time steps from 2e-5 to 0.0025: equal to the
  Professional to 3e-6.
- Full `hypo1` with and without a wall, dt 0.001 and 0.0001: sigyy to 2e-5
  over the whole path, void ratio to 2e-10.
- Professional `other/hypo1` node_dof: relative 2.5e-8 (former 2 % rule:
  7.8e-4).
- Professional `other/hypo6` (Niemunis visco with intergranular strain):
  2e-14 (before: 4.6e-5).
- Test `hypo_step_doubling1` (hypo1 stopped at t 0.025: sigyy, hyhis0,
  hyhis1).

Intergranular strain without ISA (2026-12-13, feature T2), `hypo.c`
`hypo_igs_step()`, decoded from the Professional binary
(`calculate_materi_strain_intergranular`, called once per time step from
`hypo_law`):
- It is integrated once per time step, before the stress substeps, over
  the whole strain increment `de` from the old intergranular strain h.
- Explicit Euler in nsub equal parts: `dh = de/nsub - rho^beta_r n
  (n:de/nsub)` when `n:d > 1e-11`, else `dh = de/nsub`, with n = h/|h| and
  rho = |h|/R.
- nsub = 1, 2, 4, ... doubles until the last part is at most 1e-3 |h| (or
  |h| <= 1e-9) with nsub >= 10, at most 1999.
- At the end rho = |h|/R; when rho > 1, h is scaled back to R.
- Every stress substep uses this end-of-step state (rho, n and n:d of the
  last part).
- Professional `other/hypo2`/`3`/`4`: relative 5e-9 / 4e-9 / 3e-9 (T1:
  4.1e-3 / 0.37 / 4.1e-4). Test `hypo_step_doubling_igs1` (`other/hypo3`).
- Hardcoded: the tolerance 1e-3, the minimum 10 and maximum 1999 parts,
  the 1e-9 and 1e-11 floors.

Acceptance (2026-12-13, feature T3), decoded from `hypo_law`:
- A substep below `HYPO_STEP_DOUBLING_HMIN` (0.002 dtime) is accepted
  without a check.
- The sigma error flag of the three Euler calls is judged after the two
  half steps. With an error, h is halved; below the minimum the loop stops
  and keeps the current state.
- Without an error, h is rejected only when |s2| > `HYPO_STEP_DOUBLING_FLOOR`
  (1e-9) and |s2 - s1| > 1e-3 |s2|. A void-ratio test (|e2 - e1| > 1e-3 e2)
  follows; it never fires with the per-step void ratio.
- Verified: one-step probe of a full reversal (dt >= 2.15e-3), 2.2 -> 1e-8
  from the Professional; `other/hypo1`-`4`, `6` unchanged. Test
  `hypo_step_doubling_accept1`.
- ISA: see `group_materi_plasti_hypo_strain_isa` (developer manual).

Rules that were measured and rejected: uniform substeps, other halving
factors, regrowth after an accepted substep, and the 2 % increment test
with other tolerances or reference norms. Each one fits at some time steps
and not at others.

Accuracy (hypo1, 30 iterations, dt refinement against a tolerance-1e-7
run): order 1.03, against 0.83 for the former 2 % rule. The error is about
half of the former rule's at small dt. The per-step void ratio costs
almost nothing: with a per-substep void ratio the error is almost the
same.

## Pending

- The tolerance `HYPO_STEP_DOUBLING_TOL` (1e-3), the minimum substep
  `HYPO_STEP_DOUBLING_HMIN` (0.002 dtime) and the stress floor
  `HYPO_STEP_DOUBLING_FLOOR` (1e-9) are hardcoded in `hypo.c`.
- Under `-no` / the nonlocal search the Professional ignores sigma errors;
  the GNU still halves after one. Its NaN / |sigma| > 1e12 fallback (one
  Euler step from the original state) is not implemented. Not covered by a
  test (no ISA or other `-no` probe of feature task T9 raised an error).
- ISA under `-no` takes one stress substep of the whole time step since
  feature task T9 (2026-12-13), as the other routes and the Professional;
  before it took two of dtime/2 (see `group_materi_plasti_hypo_strain_isa`).
- Near-isotropic stress: `sigma_` sets cos3theta = 1 when
  tr(dev(T/trT)^2) < 1e-9, the Professional threshold (probes: exact
  cos3theta matches the Professional at 1.07e-9 and above, the forced
  value 1 at 9.8e-10 and below). It was 1e-10 until feature task T11
  (2026-12-13, owner decision); the threshold is shared by every von
  Wolffersdorff route and no suite target moved. ISA cycle
  `group_materi_plasti_hypo_strain_isa3` with `-no`: sigyy 1.8e-7 -> 7.6e-10
  from the Professional (test `hypo_step_doubling_isa_no2`).
- Under `-no` `hyhis2` is the mobilised angle of the start-of-step
  stress (`sigma_`, post block: `smid` = `sigma_start_stress` when
  `hypo_substepping_off`), as the Professional, whose `hypo_law` calls
  `sigma(0,...)` at 0x53d95a before the stress loop and keeps the angle
  `inc_sigma` writes at 0x535843. `hyhis6` follows the Professional
  end-of-step density index in every mode (`hypoplas.cc`). Test
  `hypo_wolff_history_no1` (`other/hypo1` with `-no`: 38.66057 and
  0.575444 = Professional; before 38.633 and 0.57535). When the step
  starts with a tensile principal stress the Professional `inc_sigma`
  returns early (eigenvalue > -1e-9, 0x535ad5) without writing the angle
  and the slot keeps a stale value (`other/hypo3` last step 89.997); the
  GNU keeps the start-stress angle (DIVERGENCES class D
  HYPO-NO-HYHIS2-TENSION).
- A second-order variant (Richardson, 2 s2 - s1) is planned as a study
  (feature task T5).
