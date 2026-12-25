# materi_plasti_hypo_substepping_order

Selects the order of accuracy of the hypoplastic substepping: the first-order scheme of the Professional or a second-order GNU extension.

**Status:** GNU extension

## Description

`materi_plasti_hypo_substepping_order` selects how the hypoplastic
substeps of a time step are integrated. It applies to all time steps and
all hypoplastic element groups of the input; there is no per-group or
per-step form.

`-first`, the default, integrates each time step exactly as the
Professional does: step doubling with a tolerance of 1e-3, one void
ratio per time step and one intergranular state per time step. The
scheme is first order in the time step.

`-second` changes three things together:

1. Every accepted substep keeps the Richardson extrapolation
   `2 s2 - s1` of the stress, where `s1` is the stress after one Euler
   step and `s2` the stress after two Euler half steps. The step-doubling
   acceptance test itself is unchanged. The extrapolated stress is kept
   only when its largest principal stress does not exceed the larger of
   zero and the largest principal stress of the two-step result;
   otherwise the two-step stress stays.
2. Each substep uses the exact void ratio of its own strain increment,
   `e = (1 + e) exp(eps_vol) - 1`, instead of the end-of-step value of
   the whole time step.
3. With the intergranular strain (without ISA), the stress substeps use
   the intergranular state after half the time step, and both the half
   step and the whole step are integrated with Heun sub-increments
   instead of explicit Euler steps. The state stored at the end of the
   time step is still the one of the whole step.

The scheme is meant for coarse time steps that must be accurate. The
convergence study measures order 2 in the time step for the
von Wolffersdorff law (`other/hypo1`) and order 2.1 to 2.3 for the basic
Masin law (`other/hypo7`), against order 1 for `-first`. At equal
accuracy it needs 4 to 10 times less CPU time (`hypo1` 8.2 times,
`hypo7` 4.6 times, `hypo12` 10 times, `hypo3` 7.4 times), because it
needs fewer time steps; the cost per step is unchanged.

With the intergranular strain and the Heun sub-increments the scheme is
second order too: relative stress error of `hypo3` 4.1e-5, 9.9e-6 and
2.4e-6 for 384, 768 and 1536 steps (order 2.0), and of `hypo12` 2.1e-5,
2.8e-6 and 8.8e-7 for 1000, 2000 and 4000 steps (order 1.7 to 2.9).
The intergranular state is still frozen once per time step, so this
order shows only while the strain increment of a step stays below about
the intergranular radius `R`; with larger steps the error is still well
below `-first` but decreases more slowly.

The switch reaches the von Wolffersdorff law (with or without the
intergranular strain, the Niemunis visco law included) and the Masin
laws that run through the common substepping routine (basic, clay,
clay visco). It has no effect for the ISA intergranular strain, where
the `-first` scheme is kept, and where the step doubling is off:
`materi_plasti_hypo_substepping -no` or the control record of that time
step, and the nonlocal local-search pass.

## Syntax

```
materi_plasti_hypo_substepping_order  order
```

Any other word is an input error: `Error in data part.` followed by
`materi_plasti_hypo_substepping_order must be -first or -second.`

The record takes no index and no value besides the order word.

## Parameters

| Parameter | Meaning |
|---|---|
| `order` | `-first` (the default, the scheme of the Professional) or `-second` (second-order substepping). |

## Example

The biaxial test of the hypoplasticity page with the second-order
scheme:

```tochnog
echo -no
number_of_space_dimensions 2
materi_velocity
materi_displacement
materi_stress
materi_strain_total
materi_plasti_hypo_history
end_initia
node 1  0.00 0.00
node 2  1.00 0.00
node 3  0.00 1.00
node 4  1.00 1.00
element 1 -quad4 1 2 3 4
geometry_line 0  0.00 0.00 0.00 1.00 1.e-5
geometry_line 1  0.00 0.00 1.00 0.00 1.e-5
geometry_line 2  0.00 1.00 1.00 1.00 1.e-5
geometry_line 3  1.00 0.00 1.00 1.00 1.e-5
force_edge_normal_geometry   0  -geometry_line 3
force_edge_normal            0  -200.
bounda_dof 0  -geometry_line 0 -velx
bounda_time    0  0. 0. 1.e10 0.
bounda_dof 1  -geometry_line 1 -vely
bounda_time    1  0. 0. 1.e10 0.
bounda_dof 2  -geometry_line 2 -vely
bounda_time    2  0. -1. 1.e10 -1.
group_type           0  -materi
group_materi_memory  0  -total_linear
group_materi_plasti_hypo_wolffersdorff 0 30. 5800.e3 0.28 0.84 0.53 1.00 0.13 1.05
post_point 1 0.05 0.05
control_reset_dof                        1  -sigxx -sigyy -sigzz
control_reset_value_constant             1  -200.
control_reset_dof                        2  -hyhis0
control_reset_value_constant             2  0.6
control_timestep 20 0.001 0.004
materi_plasti_hypo_substepping_order -second
target_item 0 -post_point_dof 1 -sigyy
target_value 0 -367.151 1.e-3
target_item 1 -post_point_dof 1 -hyhis0
target_value 1 0.595157 1.e-5
end_data
```

With `-second` the axial stress is -367.151 and the void ratio 0.595157;
the same model with the default `-first` gives -367.744 and 0.595126.
The difference is the integration error of the first-order scheme.

## Notes

- The record is read in `hypoplasticity()` in `hypoplas.cc` and passed
  to the hypoplastic kernel in `hypo.c`.
- The extrapolation limit: the Richardson stress is dropped for an
  accepted substep whose extrapolated largest principal stress would be
  more tensile than that of the two-step stress, so the scheme never
  extrapolates into tension.
- Results of `-second` differ from the Professional by about the
  first-order integration error of `-first`; use `-first` when the
  Professional result must be reproduced.
- The record needs the 8-variable history initialization
  [materi_plasti_hypo_history](materi_plasti_hypo_history.md) and
  `materi_stress`.

## Differences with the Professional version

- The record is a GNU extension that the Professional does not know.
  Without the record, or with `-first`, the GNU integrates as the
  Professional. See the `HYPO-SUBSTEPPING-ORDER` row of
  [DIVERGENCES-PROFESSIONAL.md](../DIVERGENCES-PROFESSIONAL.md).
- With `-second` the results differ from the Professional by the
  first-order integration error of the Professional scheme.

## See also

- [materi_plasti_hypo_substepping](materi_plasti_hypo_substepping.md)
- [materi_plasti_hypo_history](materi_plasti_hypo_history.md)
- [group_materi_plasti_hypo_wolffersdorff](group_materi_plasti_hypo_wolfersdorff.md)
- [group_materi_plasti_hypo_intergranularstrain](group_materi_plasti_hypo_intergranularstrain.md)

## History

- 2026-12-13: record added (feature T5/T6, class C, owner decision
  S5); Richardson extrapolation, per-substep void ratio and mid-step
  intergranular state with explicit Euler sub-increments.
- 2026-12-13: Heun sub-increments for the intergranular state (feature
  task T8), removing the Euler error floor.
- Tests: `test-2026/hypo_substepping_second1`,
  `hypo_substepping_second_masin1`, `hypo_substepping_second_default1`,
  `hypo_substepping_second_error1`, `hypo_substepping_second_igs1`.
