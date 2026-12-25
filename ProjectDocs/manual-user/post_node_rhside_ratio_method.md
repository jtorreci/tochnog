# post_node_rhside_ratio_method

Selects whether `post_node_rhside_ratio` is the free-to-fixed ratio or the free right-hand side itself.

**Status:** complete

## Description

`post_node_rhside_ratio_method` chooses the rule with which
`post_node_rhside_ratio` is formed. The record is read by
`post_node_rhside_fixed_free` in `post.cc`, the routine that fills the three
right-hand-side records at the end of an equilibrium iteration.

For each principal unknown the routine sums the signed `node_rhside` values
over the nodes where the dof is prescribed and over the free nodes, in
`post_node_rhside_fixed` and `post_node_rhside_free`, and it forms the mean
absolute value of each group. By default the ratio of that unknown is the
free mean divided by the fixed mean. With `-post_node_rhside_free` the
ratio of that unknown is the free mean itself. The reported
`post_node_rhside_ratio` is always the largest ratio over the unknowns.

Two rules of the routine are worth knowing:

- When the fixed mean is below `1.e-10`, the ratio of that unknown is the
  free mean, also in the default method. With no free node the free mean is
  0, and with no prescribed node the fixed mean is 0.
- Only principal unknowns take part, and
  [post_node_rhside_ratio_dof_type](post_node_rhside_ratio_dof_type.md)
  can restrict the set further.

The ratio is the convergence measure of the solver. The equilibrium
iteration loop of `top.cc` repeats while the ratio is at least the
criterion of
[control_timestep_iterations_automatic](control_timestep_iterations_automatic.md),
and after the step `control_timestep_size_automatic_decrease` compares it
with its first value. When the material state pass of the step runs, the
routine is called once more on the final iterate, so the records of the
database hold the residual of the final iterate of the step.

## Syntax

```
post_node_rhside_ratio_method -post_node_rhside_free
```

## Parameters

| Parameter | Meaning |
| --- | --- |
| `-post_node_rhside_free` | Report the mean absolute `node_rhside` of the free nodes as the ratio of an unknown, instead of the ratio of the free mean to the fixed mean. |
| (no value) | Default: the free mean divided by the fixed mean, or the free mean when the fixed mean is below `1.e-10`. |

## Example

A von Mises plastic unit square, not converged in the default two
iterations, with the ratio set to the free right-hand side:

```tochnog
echo -no
number_of_space_dimensions 2
materi_velocity
materi_displacement
materi_stress
materi_strain_plasti
end_initia
node 1 0 0
node 2 1 0
node 3 0 1
node 4 1 1
element 1 -quad4 1 2 3 4
group_type 0 -materi
group_materi_elasti_young 0 100.
group_materi_elasti_poisson 0 0.
group_materi_memory 0 -total_linear
group_materi_plasti_vonmises 0 1.
bounda_dof 0 1 -velx
bounda_dof 1 3 -velx
bounda_dof 2 1 -vely
bounda_dof 3 2 -vely
bounda_time 0 0 0 1 0
bounda_time 1 0 0 1 0.1
bounda_time 2 0 0 1 0
bounda_time 3 0 0 1 0
post_node_rhside_ratio_method -post_node_rhside_free
control_timestep 0 1 1
target_item 0 -post_node_rhside_ratio 0 0
target_value 0 0.2223497755455 1.e-6
end_data
```

The ratio is the mean absolute `node_rhside` of the free `velx` dofs, the
largest free mean of the model. Without the record the ratio of the same
model is 0.437499516839, the free `velx` mean divided by the mean of the
prescribed `velx` nodes.

## Output

`post_node_rhside_fixed` and `post_node_rhside_free` (no index) hold one
value per unknown: the signed sum of `node_rhside` over the prescribed
nodes and over the free nodes, per principal unknown, and 0 in the slots of
non-principal unknowns. `post_node_rhside_ratio` (no index) holds the
largest ratio.

## Notes

- The record has no index and holds one value.
- Any value other than `-post_node_rhside_free` or 0 stops the run with an
  input error for the record; 0 selects the default rule.
- `node_rhside` and the records above are computed in the iteration loop, so
  they are written also with `post_apply -no`.

## Differences with the Professional version

- The Professional version also accepts `-yes` and runs on; the GNU stops
  with an input error for every value except `-post_node_rhside_free`.
- No numerical difference is known. On a three-element von Mises model with
  two iterations the default ratio 12.9442 and the free ratio 1.23884 equal
  the Professional within `1.e-4`. The manual of the Professional version
  speaks of the "size" of the right-hand side without defining it; the mean
  absolute value used here is the rule measured on the Professional.

## See also

- [post_node_rhside_ratio_dof_type](post_node_rhside_ratio_dof_type.md)
- [control_timestep_iterations_automatic](control_timestep_iterations_automatic.md)
- [post_apply](post_apply.md)

## History

The rule of the ratio and the method record were measured against the
Professional during F5 T2 V9 (BACKLOG C110, 2026-11-05).
