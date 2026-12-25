# control_post_apply

`control_post_apply` enables or suppresses post-processing during the steps of one control index.

**Status:** complete

## Description
Set the value to `-no` to skip evaluation of post records for that control index. The default is `-yes`. If post data became stale during the calculation, the end-of-run path evaluates it once more unless global `post_apply -no` is active.

## Syntax
```
control_post_apply <control_index> <-yes|-no>
```

## Parameters
| Parameter | Meaning |
|---|---|
| `control_index` | Integer control index whose steps are gated. |
| `-yes` | Evaluate post-processing. This is the default. |
| `-no` | Skip post-processing during the steps of this index. |

## Example
The second control index suppresses post-processing during its steps; the final post state is refreshed at the end of the run.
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
control_post_apply 1 -no
control_print_history 0 -post_point_dof 0 -disy
control_print_history 1 -post_point_dof 0 -disy
end_data
```

## Notes
Record metadata is defined in `db_records.cc` `db_records_initialize()`. The control gate is read through `general.cc` `materi_apply_gate_off()` and used by `top.cc`; the final refresh is handled by `miscel.cc` `exit_tn()`.

## Differences with the Professional version
None known.

## See also
[control_post](control_post.md)
