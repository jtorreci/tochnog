# materi_plasti_hypo_substepping

Switch that turns the accuracy substepping of the hypoplastic time integration on or off.

**Status:** complete

## Description

`materi_plasti_hypo_substepping` controls how the hypoplasticity laws
integrate one time step. With the default `-yes` every time step is
integrated with step doubling:

- a trial substep `h` is computed twice, once as a single Euler step of
  size `h` and once as two Euler steps of size `h/2`;
- the two-step result is kept when the stress norm and the void ratio of
  the two results differ by at most 0.1 %;
- otherwise the trial substep is halved and the test is repeated;
- a trial substep below 0.2 % of the time step is accepted without the
  test.

The trial substep starts at the whole time step, so a time step that
passes at once still advances in two substeps of half the step.

With `-no` the accuracy test is skipped and the whole time step is
integrated with one Euler step. This is faster and less accurate. A
substep in which the hypoplastic update fails is halved in both modes.

The intergranular strain is integrated once over the whole time step and
its end state is the stiffness state of every stress substep. The void
ratio is updated once per time step from the volumetric strain of the
whole step. The accepted substep size is reported in the history dof
`hyhis1`; with `-no` it equals the time step.

The control record `control_materi_plasti_hypo_substepping` sets the
switch for the time steps of one control index and wins over the global
record for those steps.

## Syntax

```
materi_plasti_hypo_substepping  switch
control_materi_plasti_hypo_substepping  index  switch
```

The global record takes no index. The control record applies to the time
steps of its index only.

## Parameters

| Parameter | Meaning |
|---|---|
| `switch` | `-yes` (the default) integrates with step doubling; `-no` takes one Euler step over the time step. |
| `index` | Index of a `control_timestep` record (control record only). |

## Example

The biaxial test on Karlsruhe sand of the hypoplasticity page, here with
the accuracy substepping switched off:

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
materi_plasti_hypo_substepping -no
target_item 0 -post_point_dof 1 -sigyy
target_value 0 -369.67 1.e-3
target_item 1 -post_point_dof 1 -hyhis1
target_value 1 0.001 1.e-5
target_item 2 -post_point_dof 1 -hyhis0
target_value 2 0.594897 1.e-5
end_data
```

With the switch off the axial stress is -369.67, `hyhis1` reports the
whole time step 0.001 and the void ratio is 0.594897. With the default
(substepping on) the same model gives -367.744, `hyhis1` = 0.00025 and
0.595126.

## Notes

- The record is read by `hypoplasticity()` in `hypoplas.cc`; the switch
  of the current control index replaces the global value.
- The nonlocal local-softening search pass runs without substepping.
- With `-no` the Masin clay laws, the von Wolffersdorff law and the
  intergranular strain with ISA all take one stress substep of the whole
  time step.
- `hyhis2` (mobilized friction angle) is evaluated at the midpoint
  stress of the last substep with substepping, and at the start-of-step
  stress with `-no`; `hyhis6` (density index) is always the end-of-step
  value.
- The record needs the 8-variable history initialization
  [materi_plasti_hypo_history](materi_plasti_hypo_history.md) and
  `materi_stress`.

## Differences with the Professional version

- In a step that starts with a tensile principal stress, `hyhis2` with
  `-no` keeps a stale value in the Professional; the GNU writes the
  angle of the start-of-step stress (row `HYPO-NO-HYHIS2-TENSION` of
  [DIVERGENCES-PROFESSIONAL.md](../DIVERGENCES-PROFESSIONAL.md)).
- `group_materi_plasti_hypo_masin_clay_visco_jm` is a GNU record without
  a Professional counterpart; it keeps its own integration kernel and
  does not use the step doubling of this switch (row
  `MASIN-CLAY-VISCO-JM`).

## See also

- [materi_plasti_hypo_history](materi_plasti_hypo_history.md)
- [materi_plasti_hypo_substepping_order](materi_plasti_hypo_substepping_order.md)
- [group_materi_plasti_hypo_wolffersdorff](group_materi_plasti_hypo_wolfersdorff.md)
- [group_materi_plasti_hypo_masin](group_materi_plasti_hypo_masin.md)
- [group_materi_plasti_hypo_strain_isa](group_materi_plasti_hypo_strain_isa.md)
- [control_timestep](control_timestep.md)

## History

- 2026-12-13: the GNU follows the Professional step-doubling scheme and
  substep; with `-no` the ISA route takes one substep (`HYPO-COS3-ISOTROPIC`
  and `HYPO-NO-HYHIS` resolved).
- Tests: `test-2026/materi_plasti_hypo_substepping1`,
  `materi_plasti_hypo_substepping2`, `hypo_step_doubling1`,
  `hypo_step_doubling_isa_no1`, `hypo_step_doubling_isa_no2`.
