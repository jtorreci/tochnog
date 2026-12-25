# control_post

`control_post` is an accepted compatibility record that has no effect in the current program.

**Status:** complete

## Description
The record is stored with one integer value at a control index, but no calculation or output routine reads it. Use `control_post_apply` when post-processing must be disabled for the steps of one control index.

## Syntax
```
control_post <control_index> <value>
```

## Parameters
| Parameter | Meaning |
|---|---|
| `control_index` | Integer control index. |
| `value` | One integer data item, normally `-yes` or `-no`. The current program does not validate or use it. |

## Example
This input runs post-processing at a print-only control index; `control_post 2 -yes` itself does not trigger that evaluation.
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
control_post 2 -yes
control_print_history 0 -post_element_force_result 0 0
control_print_history 1 -post_element_force_result 0 0
control_print_history 2 -post_element_force_result 0 0
end_data
```

## Output
None. The record does not produce output.

## Notes
Record metadata is defined in `db_records.cc` `db_records_initialize()`. No routine reads `CONTROL_POST`; the effective post-processing gate is read by `general.cc` `materi_apply_gate_off()`.

## Differences with the Professional version
None known.
