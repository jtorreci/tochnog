# materi_plasti_hypo_substepping_order

GNU extension (feature `hypo-step-doubling` T6, spec S5, 2026-12-13):
opt-in second-order hypoplastic substepping. Not in the Professional.

## Files and functions

- `tochnog.h`: enums `MATERI_PLASTI_HYPO_SUBSTEPPING_ORDER` (the record)
  and the words `FIRST`, `SECOND`, appended just before `LAST_DUMMY` (the
  `.dbs` stores raw enum values).
- `database.cc`: the record is INTEGER, length 1, class MATERI,
  `no_index` (as `MATERI_PLASTI_HYPO_SUBSTEPPING`); `name[FIRST]` "first"
  and `name[SECOND]` "second" next to `MAXFRE`. The input parser
  (`input.cc`) turns `-first` / `-second` into `-FIRST` / `-SECOND` through
  `db_number()`, as `-yes` / `-no`.
- `hypoplas.cc`, `hypoplasticity()`: reads the record (default `-FIRST`),
  stops with `materi_plasti_hypo_substepping_order must be -first or
  -second.` for any other word, and sets the thread-local
  `hypo_substepping_second` (declared `extern "C" __thread`).
- `hypo.c`:
  - globals: `hypo_substepping_second` (set by `hypoplas.cc`) and the
    static `hypo_substep_e_exp` (set by `hypo_()` for `sigma_()`);
  - `hypo_()`: `sd_second = hypo_substepping_second && sd_on &&
    !hypo_isa_on`. When true:
    1. Richardson: on an accepted substep (`!reject` after phase 2) the
       stress becomes `2 s2 - s1` (`sd_one__` holds s1). Only the stress is
       extrapolated; the void ratio and the history keep the two-half-step
       values. The acceptance test itself is unchanged;
    2. void ratio: `hypo_step_inc = 0` (so `sigma_()` starts from `his[1]`,
       the void ratio at the start of the substep, and uses the substep
       increment `dstr`) and `hypo_substep_e_exp = 1`;
    3. intergranular strain (non-ISA only): `hypo_igs_step()` is called
       twice, first on a copy over `dtime/2` and `inc/2`, whose `rho`,
       direction and `epid` feed the stress substeps, then on `new_epi`
       over the whole step for the stored state (its rho / direction /
       epid go to dummies). Both calls pass `heun = 1`: every
       sub-increment is a Heun step (T8, see below);
  - `sigma_()`: with `hypo_substep_e_exp`, after the linear and the
    `void_ratio_linear -no` determinant forms, e = (eold + 1)
    exp(tr dstr) - 1. The minimum void ratio clamp still follows.
- `hypo_substep_e_exp` is reset at `L210` with `hypo_step_inc`.

## Implementation details

- Off for ISA (`hypo_isa_on`): the ISA scheme (`hypo_isa_substep`) is not
  touched. Off without step doubling (`sd_on` false: substepping `-no` or
  the nonlocal ||D||^2 search pass).
- No extra `sigma_()` evaluations: the extrapolation uses the two results
  that the step doubling already computes.
- With the default the code path is the HEAD one: the Professional
  `other/hypo1`, `hypo3`, `hypo7`, `hypo12` give byte-identical `.dbs`
  files with the HEAD binary (`e1da3e4`) and the new one.
- Ported from the T5 probe (scratch
  `/tmp/claude-1000/s/166633996687/scratchpad/t5/hypo.c.probe2`, env
  `TN_HYPO_RICH=1 TN_HYPO_ESUB=2 TN_HYPO_IGSFRAC=0.5`). The record
  reproduces the probe: `hypo1` N=64, `hypo3` N=768, `hypo7` N=300,
  `hypo12` N=1000 give the same `.dbs` numbers (only `time_calculation`
  differs).

## Hardcoded parameters

- Richardson factor 2 (`2 s2 - s1`, Euler order 1, step ratio 2).
- Intergranular mid-step fraction 0.5.
- Intergranular sub-increments with `-second`: Heun (explicit trapezoid,
  two rate evaluations through `hypo_igs_rate()`); the sub-increment
  count and its control (`HYPO_IGS_TOL` 1e-3, `HYPO_IGS_NMIN` 10,
  `HYPO_IGS_NMAX` 1999) are the `-first` ones.
- Step-doubling tolerance `HYPO_STEP_DOUBLING_TOL` 1e-3, `HYPO_STEP_DOUBLING_HMIN`
  2e-3, `HYPO_STEP_DOUBLING_FLOOR` 1e-9: unchanged, shared with `-first`.

## T5 measurements (Log L11 of `odd/tasks/hypo-step-doubling.md`)

Relative stress error against a converged reference (16384-19200 steps,
tolerance 1e-8), 30 equilibrium iterations per step:

| test | `-first` order | `-second` order | CPU saved at equal error |
|---|---|---|---|
| `hypo1` (von Wolffersdorff) | 1.0 | 2.0 | 8.2x |
| `hypo7` (Masin basic) | 1.0 | 2.1-2.3 | 4.6x |
| `hypo3` (von Wolffersdorff + intergranular) | 1 | 0.78 (errors 9-25x lower) | 7.4x |
| `hypo12` (Masin clay + intergranular) | 1 | floor 1e-5 - 3e-5 | 10x |

The `hypo3` / `hypo12` rows are the T5 values with the explicit Euler
intergranular strain; T8 (below) makes them second order.

Richardson alone stays first order (the per-step void ratio and the
once-per-step intergranular state dominate). About 570 runs, all rc 0, no
non-compressive or NaN state. The scratch data (inputs, runs, tables
`ana*_hypo*.txt`) are in `/tmp/claude-1000/s/166633996687/scratchpad/t5`
(temporary).


## Extrapolation guard (2026-12-13, feature task T7)

`hypo_()`, accepted substep with `-second`: the extrapolated stress
2 s2 - s1 is kept only when its largest principal stress (`eigen_`) does
not exceed max(0, largest principal stress of s2); otherwise s2 stays. So
the extrapolation never pushes a compressive state into tension, and a
cohesive state that is already in tension is not made more tensile.

It is a defensive guard. Along an unloading path that decays to zero the
extrapolated value behaves like s (1 - x + x^2/2), which never changes
sign. On the reversal tests (`hypo_step_doubling_accept1`,
`hypo_step_doubling_igs1`, `hypo_wolff_igs_oedometer1` with `-second`)
it does not trigger and the results are bit-identical to the unguarded
build. No input through the public interface was found that triggers it,
so it has no RED test. Cost: two 3x3 eigenvalue calls per accepted
substep, with `-second` only.

## Intergranular error floor: Heun sub-increments (2026-12-13, feature task T8)

Cause. `hypo_igs_step()` integrates the intergranular strain h of the time
step with explicit Euler in nsub sub-increments. nsub doubles until the
last sub-increment changes h by at most `HYPO_IGS_TOL` (1e-3) of |h|, so a
sub-increment is about 1e-3 R in strain whatever the time step: the Euler
error of h is about constant over the usable range of steps (it only
starts to fall once de/`HYPO_IGS_NMIN` < 1e-3 R), and its power-of-2
rounding makes it jump from one step size to the next. That is the floor
of `-second` (T5: `hypo3` order 0.78, `hypo12` 1e-5 - 3e-5, non-monotonic).

Measured (probe binary with environment knobs, scratch
`/tmp/claude-1000/s/166633996687/scratchpad/t8.WTbs`, temporary):

- explicit Euler with a tighter tolerance (1e-5) only lowers the floor
  (`hypo3` order 0.8-1.5);
- the direction n and n:d of the end state instead of the last
  sub-increment start: no change on `hypo3`, worse on `hypo12`; dropped;
- the current mean stress instead of the start-of-step one in the Masin
  clay m_R (`masin_clay_rate` pstep 0): bit-identical results on `hypo12`;
  dropped;
- the BC reversal ramp of `hypo3` (1e-6 s): narrowing it to 1e-11 s gives
  the same errors; not a cause;
- Heun sub-increments: order 2.

Fix. With `-second` only, `hypo_igs_step(..., heun = 1)` makes every
sub-increment a Heun step: rate k1 at the start, Euler predictor, rate k2
at the predictor (`hypo_igs_rate()`, the same loading test n:d >
`HYPO_IGS_EPS` and rho^beta_r term), h = hs + (k1 + k2)/2. The reported n
and n:d are still those of the last sub-increment start, rho is |h|/R at
the end, the clamp to R is unchanged. Cost: one extra rate (one `pow`)
per sub-increment, negligible against the stress substeps. `-first`
passes `heun = 0` and runs the previous code path.

Relative stress error against a converged reference (`hypo3`: 6144 steps,
stress tolerance 1e-8, Heun intergranular tolerance 1e-6, 3072 steps
differ by 1.7e-8; `hypo12`: 16000 steps, 8000 steps differ by 4.4e-7),
30 equilibrium iterations per step, Professional inputs with prints
removed:

| test | N | `-second` Euler (`eb3f65c`) | `-second` Heun (T8) |
|---|---|---|---|
| `hypo3` | 96 | 1.36e-3 | 2.05e-4 |
| `hypo3` | 192 | 1.07e-3 | 1.66e-4 |
| `hypo3` | 384 | 6.94e-4 | 4.05e-5 |
| `hypo3` | 768 | 4.56e-4 | 9.86e-6 |
| `hypo3` | 1536 | 2.96e-4 | 2.40e-6 |
| `hypo3` observed order (384-1536) | | 0.62 | 2.04 |
| `hypo12` | 100 | 1.10e-4 | 2.17e-4 |
| `hypo12` | 250 | 4.83e-6 | 1.39e-4 |
| `hypo12` | 500 | 1.86e-6 | 7.28e-5 |
| `hypo12` | 1000 | 4.09e-5 | 2.09e-5 |
| `hypo12` | 2000 | 3.11e-5 | 2.83e-6 |
| `hypo12` | 4000 | 2.25e-5 | 8.78e-7 (reference level) |
| `hypo12` observed order (1000-2000) | | 0.39 | 2.89 |

`hypo12` reaches order 2 only when the strain step is below about R
(5e-5, N >= 1000 here): with larger steps the intergranular state
saturates inside one step and the frozen mid-step state dominates. The
small Euler errors at N 250-500 are a cancellation (the Euler error is not
monotonic in N), not accuracy. `hypo1` and `hypo7` (no intergranular
strain) do not call `hypo_igs_step()`: unchanged.

Test: `hypo_substepping_second_igs1` (`hypo3` in 384 steps, sigxx / sigyy
within 2e-5 / 1e-5 of the reference; Euler misses by 9.5e-5 / 4.2e-5,
Heun 6.2e-6 / 1.4e-6). RED rc 1 before, GREEN rc 0 after.

## Pending

- Intergranular state frozen per time step (mid-step): second order only
  once the strain step is below about R; a per-substep intergranular
  update would remove that limit but changes the scheme structure.
- ISA not covered: the record is ignored with `group_materi_plasti_hypo_strain_isa`.
- The `-no` path (one Euler step per substep) is not extrapolated: the
  record has no effect there.
- No control-index variant (`control_materi_...`).
