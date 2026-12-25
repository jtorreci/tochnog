# control_print_frequency_timestep

`control_print_frequency_timestep` limits ordinary control-print output to every nth step.

**Status:** complete

## Description
Set a positive integer step interval at a control index. The counter advances on each step, and a gated print occurs every nth step and at the end of the control increment.

## Syntax
```
control_print_frequency_timestep <control_index> <steps>
```

## Parameters
| Parameter | Meaning |
|---|---|
| `control_index` | Integer control index whose ordinary `control_print_*` records are gated. |
| `steps` | Integer step interval `> 0`. Values `<= 0` are an error. |

## Example
Control index 22 prints every fifth step and at the increment end; index 23 prints every step.
```tochnog
echo -no
number_of_space_dimensions 2
materi_velocity
materi_velocity_integrated
materi_stress
end_initia

bounda_time  0  0 0 100 0
bounda_time  1  0 0 100 0
bounda_time  2  0 0.01 100 0.01
bounda_unknown  0  -ra 1 2 -ra -vely
bounda_unknown  1  -ra 1 2 -ra -velx
bounda_unknown  2  -ra 3 4 -ra -vely
control_print_history  22  -node_dof 4 -sigxx
control_print_frd  22  -separate_sequential
control_print_dof  22  -separate_index
control_print_dof  23  -separate_index
control_print_frequency_timestep  22  5
control_timestep  22  0.04 0.4 0.01 0.01
control_timestep  23  0.04 0.4 0.01 0.01
element  1  -quad4 1 2 3 4
element_group  1  0
group_materi_density  0  1
group_materi_elasti_poisson  0  0
group_materi_elasti_young  0  1000
group_materi_memory  0  -updated_without_rotation
group_type  0  -materi
node  1  0 0
node  2  1 0
node  3  0 1
node  4  1 1
options_convection   -no
options_inertia   -no
options_mesh   -fixed_in_space -fixed_in_space
options_processors   1
options_stabilization   -static
post_point  1  0.5 1
node_dof  1  0 0 0 0 0 0 0 0 0 0
node_dof  2  0 0 0 0 0 0 0 0 0 0
node_dof  3  0 0 0 0 0 0 0 0 0 0
node_dof  4  0 0 0 0 0 0 0 0 0 0
end_data
```

## Notes
If both frequency records exist at one index, `control_print_frequency_timeinterval` takes precedence. `control_print_history` and `control_print_data_versus_data` are not gated by this record.

Record metadata is defined in `db_records.cc` `db_records_initialize()`. The step counter is implemented in `top.cc` `control_print_frequency_allowed()`.

## Differences with the Professional version
None known.

## See also
[control_print_frequency_timeinterval](control_print_frequency_timeinterval.md)
