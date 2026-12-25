# post_solve_material_state_pass

The extra material evaluation that the solver performs on the solved velocity after the last equilibrium iteration of every time step.

**Status:** complete

## Description

Within a time step the program repeats equilibrium iterations: it evaluates
the material on the current velocity, assembles the system and solves for a
new velocity. The material evaluation of an iteration therefore uses the
velocity of the previous iteration. Without a further evaluation, the state
stored at the end of the step would lag one iteration behind the solved
velocity. That applies to the integration-point stress, strain, plastic
strain and hardening, to the nodal strain, plastic strain and kappa dofs,
and to the history that the next step starts from. With only a few
iterations the reported state could be visibly wrong.

After the last equilibrium iteration of every step the solver evaluates the
material once more on the final solved velocity. That state is the output of
the step and the history of the next step. The pass is set in the step loop
of `top()` in `top.cc` with `material_state_post_pass`; `elem.cc` skips the
system matrix during it. It does not solve, so it costs about one extra
element loop per step.

The pass has no keyword and is always on. It is most visible with one
iteration per step, for example `control_timestep_iterations <index> 1`, or
with an explicit-like run that stops after the minimum number of iterations.

## Syntax

None; the pass has no record. It applies to an input that solves principal
unknowns, and it is switched off only by the settings listed under Notes.

## Parameters

| Parameter | Meaning |
| --- | --- |
| (none) | The pass has no parameter; it is automatic. |

## Example

A one-dimensional bar with a fixed left end and a prescribed velocity of 1
at the right end, with one equilibrium iteration per step:

```tochnog
echo -no
number_of_space_dimensions 1
materi_velocity
materi_velocity_integrated
materi_strain_total
materi_stress
end_initia
node 1 0
node 2 1
node 3 2
element 1 -bar2 1 2
element 2 -bar2 2 3
bounda_dof 0 1 -velx
bounda_time 0 0.
bounda_dof 1 3 -velx
bounda_time 1 1.
group_type 0 -materi
group_materi_elasti_young 0 1.
control_timestep 0 0.01 0.06
control_timestep_iterations 0 1
target_item 0 -node_dof 2 -velx
target_value 0 0.5 1.e-10
target_item 1 -node_dof 2 -eptxx
target_value 1 0.03 1.e-10
target_item 2 -node_dof 2 -sigxx
target_value 2 0.03 1.e-10
end_data
```

The middle node carries `velx` 0.5 in every step and the bar ends with the
total strain `eptxx` 0.03 and the stress `sigxx` 0.03, which is the
analytic value for a bar of length 2 stretched by a velocity of 1 over 6
steps of 0.01 with a modulus of 1.

## Notes

- The pass is not applied with the `-diagonal` solver, with
  `options_elementloop -no`, and with the nonlocal softening variable
  (`options_nonlocal_softvar`). Those keep the scheme in which only the
  nodal stress is refreshed after the solve.
- For every physics, including inertia, slide and contact, the force terms
  of an equilibrium iteration are applied on the final iterate too. The
  reported `node_rhside` of the step is therefore the full residual of the
  final iterate.
- `post_node_rhside_fixed`, `post_node_rhside_free` and
  `post_node_rhside_ratio` of the step are also those of the final iterate,
  see [post_node_rhside_ratio_method](post_node_rhside_ratio_method.md).
- The nodal dofs and the next step start from the state of the pass, so a
  first step with a small load or a small velocity increment is reported at
  its final value.

## Differences with the Professional version

No known differences.

## See also

- [post_node_rhside_ratio_method](post_node_rhside_ratio_method.md)
- [control_timestep](control_timestep.md)

## History

The pass was added on 2026-10-10 (F4 T5, BACKLOG C35). Inertia followed with
F4 T6d, slide and contact with F4 T6e, and the full residual of the final
iterate for `node_rhside` with F4 T6f. On the example above the middle node
reported `velx` 0.5, 1, 1, 0.5, 0, 0 over the six steps before the pass.
