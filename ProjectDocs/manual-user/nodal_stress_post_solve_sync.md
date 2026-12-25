# nodal_stress_post_solve_sync

The nodal stress is re-evaluated from the solved velocity at the end of every time step, so the reported stress is in sync with the final velocity.

**Status:** complete

## Description

The stress dofs are not part of the solved unknown vector. In an equilibrium
iteration the material is evaluated on the velocity of the previous iterate,
so the stress assembled there trails the solved velocity by one iteration.

When a model uses the nodal stress field (`materi_stress`), the pass described
here re-evaluates the stress from the solved velocity once the equilibrium
iterations of the step have finished. The reported stress of the step is then
the stress of the final velocity, not of the iterate before it. Only the final
state of a step is reported, so the pass runs once per step and costs one
stress-only element pass per step.

The pass covers the six stress components in the compacted order `sigxx`,
`sigxy`, `sigxz`, `sigyy`, `sigyz`, `sigzz`. It updates only the stress slots
of the nodal right-hand side and left-hand side and the stress dofs; the other
dofs, the element state and the solution are not touched.

### When this pass runs

Since the material state pass of
[post_solve_material_state_pass](post_solve_material_state_pass.md) is the
default, the full material state, not only the stress, is re-evaluated on the
final velocity in every ordinary model. This stress-only pass is what remains
for the models in which the material state pass does not run:

- the `-diagonal` solver (`options_solver -diagonal`);
- `options_elementloop -no`;
- the nonlocal softening variable (`options_nonlocal_softvar`).

A model without unknowns (`number_unknowns` 0) runs neither pass, and so
does a model without the nodal stress field.

The reported stress is the same in both paths: it is the recovery of the
integration-point stress evaluated on the solved velocity. A model whose
stress lags the velocity therefore needs one of the conditions above.

## Syntax

No keyword. The pass runs automatically when the nodal stress is a recovered
field (`materi_stress`) and the material state pass does not run.

## Parameters

None.

## Example

Two `bar2` elements in series, node 1 fixed, node 3 pulled with `velx` = 1,
one equilibrium iteration per step, with the `-diagonal` solver so that the
stress-only pass is the one that runs:

```tochnog
echo -no
number_of_space_dimensions 1
materi_velocity
materi_displacement
materi_strain_total
materi_stress
end_initia
options_solver -diagonal
node 1 0
node 2 1
node 3 2
element 1 -bar2 1 2
element 2 -bar2 2 3
group_type 0 -materi
group_materi_elasti_young 0 1.
group_materi_memory 0 -total_linear
bounda_dof 0 1 -velx
bounda_time 0 0.
bounda_dof 1 3 -velx
bounda_time 1 1.
control_timestep 0 1. 1.
control_timestep_iterations 0 1
target_item 0 -node_dof 2 -velx
target_value 0 0.5 1.e-10
target_item 1 -node_dof 2 -sigxx
target_value 1 0.5 1.e-10
end_data
```

With one iteration the free node 2 solves to `velx` 0.5, and its reported
stress is already `sigxx` 0.5 in that same step, the strain of the solved
velocity, instead of the stress of the pre-solve iterate.

## Notes

- The pass does not solve and does not build a system matrix. Its element
  loop is restricted to the stress recovery, and the non-stress entries of
  the nodal right-hand side and left-hand side are saved and restored around
  it, because the structural elements bypass the material gate.
- The recovery form is the absolute weighted average described on
  [nodal_stress_recovery](nodal_stress_recovery.md) for the stress only: in
  this pass `materi()` (`materi.cc`) returns after the stress block, so it
  does not re-evaluate the nodal strain tensors of
  [nodal_strain_recovery](nodal_strain_recovery.md).
- The canonical lag case is a partially deleted element with a reset stress
  and a non-conforming tie (`mpc5`): the run now reports `sigyy` 0.5 at one
  iteration, as the Professional does, instead of 1.0.

## Differences with the Professional version

No known differences. The one-iteration reporting lag of the stress is closed:
the Professional reports the stress of the same pass, and the GNU reports it
at the same iteration count. The former one-iteration lag of the full material
state is closed too, by the post-solve material state pass of
[post_solve_material_state_pass](post_solve_material_state_pass.md).

## See also

- [post_solve_material_state_pass](post_solve_material_state_pass.md)
- [nodal_stress_recovery](nodal_stress_recovery.md)
- [nodal_strain_recovery](nodal_strain_recovery.md)

## History

- Stress-only post-solve sync (called `nodal_stress_post_solve_sync` since):
  active since 2026-09-15, closing the one-iteration reporting lag of `mpc5`
  (sigyy 0.5 at k = 1 instead of 1.0).
- Hoisted after the equilibrium loop, once per step instead of once per
  iteration: 2026-09-16.
- The full post-solve material state pass became the default: F4 T5,
  2026-10-10, with inertia F4 T6d C52 and slide and contact F4 T6e C53,
  2026-10-11; the stress-only sync remains for the `-diagonal` solver,
  `options_elementloop -no` and the nonlocal softening variable.
- Absolute nodal stress recovery in every case (also with
  `materi_strain_total`): STRESS-RECOVERY-INCREMENTAL closed, 2026-12-06.
