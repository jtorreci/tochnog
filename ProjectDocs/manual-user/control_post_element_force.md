# control_post_element_force

Skips the `post_element_force` evaluation during the timesteps of one control index.

**Status:** complete

## Description

`control_post_element_force <index> -no` stops the evaluation of the
`post_element_force` records during the timesteps of control index `index`,
which saves CPU time on a large section-force post-processing set. The other
post records continue to be evaluated. The default is `-yes`: an absent record,
`-yes`, or any value other than `-no` leaves the evaluation enabled.

A global `post_apply -no` or a control `control_post_apply <index> -no` also
skips `post_element_force`, because those switches disable all post records.
The conversion is gated by both `materi_apply_gate_off( POST_APPLY,
CONTROL_POST_APPLY )` and `control_materi_gate_off( CONTROL_POST_ELEMENT_FORCE )`.

When a step is skipped, the program marks the `post_element_force` result as
stale. A later control index without timesteps re-evaluates a stale result once
if its own gates are enabled, and at the end of the run `exit_tn()` evaluates a
stale result once more unless the global `post_apply` is `-no`. A skipped step
therefore keeps the previous result values until that refresh.

## Syntax

```
control_post_element_force <index> <-yes|-no>
```

`control_post_element_force` is an `INTEGER` control record of length 1 with
data class `CONTROL`, indexed by the control index (`db_records.cc`). It has no
companion record.

## Parameters

| Parameter | Meaning |
|---|---|
| `index` | Control index, the same index as the `control_timestep` record whose timesteps are gated. |
| `-yes` | Evaluate the `post_element_force` records during this index. This is the default; an absent record also enables them. |
| `-no` | Skip the `post_element_force` evaluation during this index. Other post records and `post_point_dof` keep updating. |

## Example

A `-quad4` cantilever is held on its left and bottom edges and pulled at the
top over two control indices of five steps each. At control index 1
`control_post_element_force 1 -no` skips the `post_element_force` evaluation,
so the result stays at its index 0 value during that index and is evaluated
once more at the end of the run. The target reports the final
`post_element_force_result` value 12.0879121 and the top displacement 0.0055:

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
group_materi_memory 0 -total_linear
group_materi_elasti_young 0 1000.
group_materi_elasti_poisson 0 0.3
geometry_line 1 0 0 1 0 0.01
geometry_line 2 0 0 0 1 0.01
geometry_line 3 0 1 1 1 0.01
bounda_dof 0 -geometry_line 1 -vely
bounda_dof 1 -geometry_line 2 -velx
bounda_dof 2 -geometry_line 3 -vely
bounda_time 2 0 0 1 0.02
post_point 0 0.5 0.5
post_element_force 0 0. 1. 0. 0. 0.5 0.
post_element_force_geometry 0 -geometry_line 1
control_timestep 0 0.1 0.5
control_timestep 1 0.1 0.5
control_post_element_force 1 -no
control_print_history 0 -post_element_force_result 0 0
control_print_history 1 -post_element_force_result 0 0
target_item 0 -post_element_force_result 0 0
target_value 0 12.0879121 1.e-6
target_item 1 -post_point_dof 0 -disy
target_value 1 0.0055 1.e-9
end_data
```

## Notes

- Implementation: metadata in `db_records_initialize()` (`db_records.cc`);
  the timestep path of `top()` in `top.cc` tests
  `materi_apply_gate_off( POST_APPLY, CONTROL_POST_APPLY )` (`general.cc`) and
  `control_materi_gate_off( CONTROL_POST_ELEMENT_FORCE )` (`general.cc`) before
  calling `post_element_force_calculate()` in `calcul_force.cc`. The stale flag
  is `post_element_force_stale` in `init_state.h`; the control-index path
  without timesteps in `top()` and `exit_tn()` in `miscel.cc` clear it after a
  recomputation.
- `control_materi_gate_off()` returns true only for the exact value `-no` at
  the running control index; an absent record, `-yes` or another value returns
  false.
- At the end of the run the stale recomputation is gated only by the global
  `post_apply`, not by `control_post_apply` or `control_post_element_force`; a
  global `post_apply -no` leaves the result uncomputed.

## Differences with the Professional version

None known.

## See also

- [post_element_force](post_element_force.md)
- [post_apply](post_apply.md)
- [control_post_apply](control_post_apply.md)
- [control_timestep](control_timestep.md)
