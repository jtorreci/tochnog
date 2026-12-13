# materi_plasti_hypo_substepping_order

## Description

Order of the hypoplastic substepping. A GNU extension, not in the
Professional.

With `-first` (the default) each hypoplastic time step is integrated as in
the Professional 02-08-2026: step doubling with a tolerance of 1e-3 (see
`materi_plasti_hypo_substepping`), a void ratio computed once per time step
and an intergranular strain state computed once per time step. This scheme
is first order in the time step.

With `-second` three changes are made, always together:

1. **Richardson extrapolation.** Every accepted substep keeps 2 s2 - s1,
   where s1 is the stress after one Euler step and s2 the stress after two
   Euler half steps. The step-doubling acceptance test is unchanged.
2. **Void ratio per substep.** Each substep uses the exact void ratio of
   its own strain increment, e = (1 + e_start) exp(eps_vol) - 1, instead of
   the end-of-step value.
3. **Intergranular state at mid-step (EXPERIMENTAL).** With the
   intergranular strain (without ISA), the stress substeps use the
   intergranular state after half the time step. The state at the end of
   the time step is still the one stored.

Why it is useful: the convergence study of the feature (T5, Professional
tests `other/hypo1`, `hypo3`, `hypo7`, `hypo12`, 30 equilibrium iterations
per step) measured:

- order 2 in the time step for von Wolffersdorff (`hypo1`: order 2.0) and
  Masin basic (`hypo7`: order 2.1-2.3), against order 1 for `-first`;
- at equal accuracy, 4 to 10 times less CPU: `hypo1` 8.2x, `hypo7` 4.6x,
  `hypo12` 10x, `hypo3` 7.4x. The gain comes from fewer time steps; the
  cost per step is the same (no extra stress evaluations).

The intergranular part is **experimental**. It cuts the error of the
intergranular tests 9 to 25 times, but it is not second order: `hypo3`
(von Wolffersdorff with intergranular strain) shows order 0.78, and
`hypo12` (Masin clay with intergranular strain) reaches an error floor of
1e-5 to 3e-5 relative.

Scope:

- routes: von Wolffersdorff (with or without the intergranular strain,
  Niemunis variants included) and the Masin laws that run through the
  common substepping (basic, clay, clay visco);
- ignored for the ISA intergranular strain (`group_materi_plasti_hypo_strain_isa`):
  the `-first` scheme is kept;
- no effect when the step doubling is off: `materi_plasti_hypo_substepping
  -no` (or its control record for that time step), and the nonlocal
  search pass.

Use it when a coarse time step must be accurate. Results differ from the
Professional (by the integration error of `-first`, which is the larger
one).

## Syntax

```
materi_plasti_hypo_substepping_order  order
```

| Parameter | Meaning |
|---|---|
| `order` | `-first` (default, the Professional scheme) or `-second` (second-order substepping). Any other word is an input error: `materi_plasti_hypo_substepping_order must be -first or -second.` |

There is no index and no control-index variant: the record applies to all
time steps and all hypoplastic groups.

## Example

```
group_materi_plasti_hypo_wolffersdorff 0 30. 5800.e3 0.28 0.84 0.53 1.00 0.13 1.05
materi_plasti_hypo_substepping_order -second
control_timestep 20 0.0003125 0.04
control_timestep_iterations 20 30
```

Tests (`validation-suite/test-2026`):

- `hypo_substepping_second1`: Professional `other/hypo1` in 128 steps; node
  1 sigyy, sigzz and hyhis0 within 0.02 / 0.08 / 1e-5 of the converged
  reference (the default misses them: 0.081 / 0.34 / 4e-5 off);
- `hypo_substepping_second_masin1`: Professional `other/hypo7` (Masin basic)
  in 300 steps; sigyy and hyhis0 within 0.012 / 2e-5 of the converged
  reference (the default: 0.040 / 1.7e-4 off);
- `hypo_substepping_second_default1`: `-first` equal to the run without the
  record;
- `hypo_substepping_second_error1`: a word other than `-first` / `-second`.

## Differences with the Professional version

- The record is a GNU extension: the Professional 02-08-2026 does not know
  it. Without the record, or with `-first`, the GNU integrates as the
  Professional (DIVERGENCES row HYPO-SUBSTEPPING-ORDER, class C).
- With `-second` the results differ from the Professional by about the
  first-order integration error of the Professional.
