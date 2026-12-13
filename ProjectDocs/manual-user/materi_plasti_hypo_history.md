# materi_plasti_hypo_history

## Description

`materi_plasti_hypo_history` (manual Professional 4.23) is an
initialization option that declares the **eight hypoplasticity history
variables** of the Professional, named `hyhis0` .. `hyhis7`. It is the
per-model name of the generic `materi_history_variables` for the
hypoplasticity laws, but with a FIXED number of variables (8) and with
the Professional basenames.

The eight variables (manual Professional 4.23) are:

| Slot | Name   | Meaning                                      |
|------|--------|----------------------------------------------|
| 0    | hyhis0 | void ratio e                                 |
| 1    | hyhis1 | substep size                                 |
| 2    | hyhis2 | mobilized friction angle                     |
| 3    | hyhis3 | stiffness measure                            |
| 4    | hyhis4 | structure s (sensitivity)                    |
| 5    | hyhis5 | overconsolidation ratio                      |
| 6    | hyhis6 | density index                                |
| 7    | hyhis7 | intergranular rho                            |

The variables share the same dof mechanism as the generic history
variables (`materi_history_variables`): one dof per variable, integrated
in the element loop. The only differences are the fixed count (8) and
the `hyhis` basename, so the dofs are addressable in
`target_item`/`post_point_dof`/`control_reset_dof` with the Professional
names (`-hyhis0`, `-hyhis4`, ...).

## Usage

In the initialization part, together with the mechanical dofs:

```
materi_velocity
materi_displacement
materi_stress
materi_strain_total
materi_plasti_hypo_history
end_initia
```

The initial void ratio is normally set with a reset:

```
control_reset_dof              2  -hyhis0
control_reset_value_constant   2  0.645
```

## Parameters

| Record | Meaning |
|--------|---------|
| `materi_plasti_hypo_history` | Declares the 8 hypoplasticity history variables `hyhis0`..`hyhis7` (no number follows the keyword). |

## Notes

- The kernel mapping (manual Professional 4.23): `hyhis0` is the void
  ratio `e` and `hyhis4` is the structure/sensitivity `s`. The Masin
  clay kernel (`masin_umat`) reads exactly these slots. The legacy
  `materi_history_variables` layout (e at `hisv6`, sensitivity at
  `hisv7`) is still honoured when the generic keyword is used instead.
- Requires `materi_stress` in the initialization part (checked by the
  group self-checks for the hypoplasticity group records).
- The corpus tests hypo1..hypo13 use this keyword; hypo2 and hypo4 pass
  rc=0 with the targets of the Professional.

## Post-processing slots of von Wolffersdorff (2026-12-06, K14)

With `group_materi_plasti_hypo_wolffersdorff` the slots hold, as the
Professional 02-08-2026:

- `hyhis2`: mobilized friction angle (Mohr, degrees) of the midpoint
  stress of the last substep, (start + end)/2; with
  `materi_plasti_hypo_substepping -no`, of the start-of-step stress
  (since 2026-12-13). Exception: when the step starts with a tensile
  principal stress the Professional leaves a stale value there (for
  example 89.997 in `other/hypo3` with `-no`); the GNU writes the angle
  of the start stress (DIVERGENCES HYPO-NO-HYHIS2-TENSION).
- `hyhis3`: size sqrt(Mijkl Mijkl) of the tangent of the last substep,
  with the intergranular strain factors.
- `hyhis6`: density index (ec - e)/(ec - ed) of the end-of-step void
  ratio and stress (pressure-dependent limit void ratios with
  p3 = max(-tr T, 0)); 0 when ec and ed coincide (since 2026-12-13;
  before, 1 - re of the last stiffness evaluation, off by about 1e-3).
- `hyhis7` (with intergranular strain, also the Niemunis visco law):
  rho = |delta|/R of the intergranular strain, at most 1.

Before, `hyhis2` was the angle of the end stress, `hyhis3` the relative
void ratio re, and `hyhis6` and `hyhis7` were 0. None of these slots is
read back by the law. The `materi_history_variables` layout is unchanged.

## Differences with the Professional version

- `hyhis1`, the substep, is the substep of each program (former
  DIVERGENCES HYHIS1-SUBSTEP; since 2026-12-13 both programs use the same
  substep scheme, so the slot agrees, `hypo10` included). Before that, where the substeps differ, so do `hyhis2` and
  `hyhis3`, because both are evaluated in the last substep. Example:
  `hypo10`, one Professional substep, two GNU substeps: `hyhis2` 0.0923
  against 0.138. Where they are equal (`hypo1`, `hypo2`, `hypo4`), they
  agree to the state difference: `hyhis3` 0.06 to 0.7 %.
- `hypo3` (a strain reversal) and `hypo2` at dt 1e-4 have different stress
  paths in the two programs (time discretisation, DIVERGENCES K14b), so
  their slots differ (before 2026-12-13; since then the GNU follows the
  Professional intergranular scheme and `hypo3` is equal). `hypo2` converges in both programs as dt goes to 0:
  at dt 1e-6 the Professional gives sigxx -0.173614 and `hyhis2` 11.4751,
  the GNU -0.173649 and 11.4770.
