# group_materi_plasti_visco_power

## Where implemented

- `database.cc` (db_initialize): record metadata. `data_length = 3`
  (storage width), `fixed_length = 0` — variable length so BOTH the
  Professional layout `eta p` (manual 6.748) and the legacy GNU layout
  `eta p f_ref` parse.
- `stress.cc` (`set_stress`, read block ~line 471): the record is read
  with a dedicated length variable (`visco_power_length`); `f_ref` is
  taken from the stored third value when present, otherwise set to 1.0
  (the Professional power law has no reference stress).

## Implementation details

The plastic multiplier of the viscoplastic branch is

```
lambda = eta * scalar_power(f/f_ref, p)          (power model)
lambda = gamma * (-pressure) * exp(alpha*f)      (exponential model)
```

and the plastic strain increment is `inc_epp = lambda * dtime *
plasti_dir` (`stress.cc`, "plastic strain part"). With `f_ref = 1` the
power law reproduces the manual 2.2.11 form `eps_dot^plas_kl =
eta*(f)^p * d f_flow/d sigma_kl`.

Rate function `visco_power_rate()` (stress.cc, C183): `eta *
(f/f_ref)^p` for `f > 0`, 0 for `f <= 0` (Macaulay bracket), the plain
power when `group_materi_plasti_visco_always -yes`.

The two record branches are exclusive: `group_materi_plasti_visco_
exponential` (fixed 2-value) is tested first, then the power record.

## Verification

Corpus tests `visc_pl1` (eta=1.e-1, p=1: stress overshoots the tensile
strength and relaxes to the yield surface; Professional .dbs sigxx =
1.0243 vs GNU within the 0.1 target), `visc_pl2` (eta=1.e-6: creep
negligible over the analysed time span, elastic sigxx = 2.0 within
1.e-3) and `validation_12` (nonlocal tension with two material zones
and kap hardening; target kap = 0.0065 met). Legacy 3-value inputs
(examp19) keep the `f/f_ref` role.

## Pending

- None (`group_materi_plasti_visco_power_name` / `_value` were added
  in F5 T3 D2, see their own page).

## Hardcoded data

- `f_ref = 1.` when the Professional 2-value layout is used.
- `EPS_VISCO` caps the exponential argument (shared with the
  exponential law); `EPS_LAMBDA` is the plastic seed multiplier.

## Time step (F4 T3, 2026-10-09)

`set_stress()` (stress.cc) integrates `lambda*dtime` with the time step
of the CURRENT step (`DTIME` VERSION_NEW). It read VERSION_NORMAL (the
previous step; 0 in the first step) before BACKLOG C33 was resolved.
Verified on the Professional 02-08-2026 (1D bar, tension 1, visco_power
0.1 1, dt 0.5 then 1: sigxx 2.666667, old GNU 2.818182); test
`test-2026/materi_plasti_visco_power_dt1`.

## Converged return (C183, 2026-12-11)

`set_stress()` solves `g(lambda) = lambda - rate(f(lambda)) = 0` per
step (power and exponential laws):

- Convergence: `|lambda - rate| <= EPS_VISCO_RESIDUAL (1e-10) *
  (|lambda| + |rate|)`. The rate-independent tests (`|f| < EPS_F`,
  `|f - f_previous| < EPS_EPS_F*EPS_F`) are kept only for plasticity
  without visco. They accepted wrong states: the first substitution
  landing on `f = 0` (`E eta dt = 1`: f 0 instead of f_tr/2), and two
  iterates on the tension cap `f = -t` after an overshoot (E 1e4, dt 0.1:
  eppxx 8.3e-4 instead of 1e-5).
- Iterate: the first one is `lambda = rate(f_tr)`, which always lies
  above the root, so the bracket `[0, rate(f_tr)]` exists from the second
  iteration; then always the Illinois regula falsi step (exact for a
  linear g). The plain substitution of C117 contracted only by
  `E eta dt` per iteration and, with the Macaulay rate, landed on the lower
  end `lambda = 0` and cycled.
- When the upper end has `f <= 0` (rate 0, g = lambda) and the lower
  end `f > 0`, the next iterate is the chord of `f` to `f = 0` (power law
  without `visco_always`): Illinois only halves lambda there.
- `max_iter_visco` 30 (was 10; `p = 2` needs about 12 iterations), 2 with
  `materi_plasti_f_nonlocal` (the nonlocal fn is fixed in the step, so
  the second iteration has `g = 0`).
- Test `test-2026/visco_power_return1` (three bars, one step: E eta dt
  1000, 1 and p 2 against the closed-form backward Euler values; RED old
  binary: f -1 / 1.6e-13 / -1).
- Professional 02-08-2026: class D `C183-VISCO-RETURN` (not converged
  for E eta dt > ~1).
