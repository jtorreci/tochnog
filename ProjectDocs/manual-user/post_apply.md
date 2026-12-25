# post_apply

Switches the post-processing records on or off, for the whole run or for one control index.

**Status:** complete

## Description

`post_apply` is the global switch of the post-processing records. With
`-no` the records that are evaluated at every step close are skipped: what
`post()` in `post.cc` and `calculate()` in `calcul.cc` evaluate, and
`post_element_force_calculate()` in `calcul_force.cc`, which `top()` in
`top.cc` gates with `control_post_element_force` before it calls
`step_close()`.

`control_post_apply` holds the same switch for one control index.
`materi_apply_gate_off()` in `general.cc` reads the global record first and
then the control record at the control index of the current timestep, so the
control record overrules the global one: `post_apply -no` with
`control_post_apply 1 -yes` evaluates the post records in control index 1
only.

The records that are filled outside the step close stay: the records
`post_node_rhside_ratio`, `post_node_rhside_fixed` and
`post_node_rhside_free`, which `post_node_rhside_fixed_free()` in `post.cc`
writes from the solve loop. The switch saves time in large runs whose
post-processing is not needed.

## Syntax

```
post_apply -yes
post_apply -no
control_post_apply <index> -yes
control_post_apply <index> -no
```

## Parameters

| Parameter | Meaning |
| --- | --- |
| `-yes` | Evaluate the post records (default). |
| `-no` | Skip the post records, for the whole run or for the timesteps of control index `<index>`. |
| `index` | Control index of `control_post_apply`; it overrules `post_apply` for the timesteps of that index. |

## Example

The base model with a small imposed velocity so that the solution is not
zero, one `post_point` record and the switch off:

```tochnog
echo -no
number_of_space_dimensions 2
materi_velocity
materi_displacement
materi_stress
end_initia
node 1 0 0
node 2 1 0
node 3 0 1
node 4 1 1
element 1 -quad4 1 2 3 4
group_type 0 -materi
group_materi_elasti_young 0 1
group_materi_elasti_poisson 0 0
group_materi_memory 0 -total_linear
bounda_dof 0 1 -velx
bounda_dof 1 3 -velx
bounda_dof 2 1 -vely
bounda_dof 3 2 -vely
bounda_time 0 0 0 1 0
bounda_time 1 0 0 1 0
bounda_time 2 0 0 1 0
bounda_time 3 1.
post_point 0 0.5 0.5
post_apply -no
control_timestep 0 1 1
target_item 0 -node_dof 2 -disy
target_value 0 1. 1.e-9
end_data
```

The run completes and the target is met, but the database has no
`post_point_dof` record: the `post_point` record was skipped.

## Notes

- With `post_apply -no` the records that the step close evaluates are never
  created and are absent from the final `.dbs` file.
- With `control_post_apply <index> -no` the post results keep the value of
  the last evaluated step; a record that did not exist yet stays absent.
- Unless the global `post_apply -no` is set, the post records skipped in the
  last timesteps are evaluated once more in `exit_tn()` (`miscel.cc`), so the
  final database and the `target_item` checks hold the end state. That extra
  pass does not run `post_integrate()`, which is called only at a normal step
  close.
- `post_apply` takes no index; the indexed form is `control_post_apply`.
- `control_post` is accepted and has no effect: the post records are
  evaluated at every step close, also of a control index without timesteps.

## Differences with the Professional version

- The Professional manual writes `post_apply index switch`. In this program
  `post_apply` has no index and reads one switch (`post_apply -no`); an index
  after `post_apply` stops the input.
- The summed output records (`post_force_edge_summed`, `post_group_volume_summed`
  and the family of [post_global_summed](post_global_summed.md)) are computed
  only when a `target_item` or `control_print` asks for them. See
  [DIVERGENCES-PROFESSIONAL.md](../DIVERGENCES-PROFESSIONAL.md), row
  `POST-GROUP-VOLUME-ON-DEMAND`.

## See also

- [control_post_element_force](control_post_element_force.md)
- [control_post](control_post.md)
- [control_timestep](control_timestep.md)

## History

The gate, the per-index override and the final re-evaluation were aligned
with the Professional (02-08-2026) and are covered by
`validation-suite/test-2026/post_apply1.dat`, `post_apply2.dat` and
`control_post_apply1.dat`.
