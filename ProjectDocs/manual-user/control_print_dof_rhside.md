# control_print_dof_rhside

`control_print_dof_rhside` writes the assembled right-hand-side value for each primary unknown.

**Status:** Professional alias

## Description
This name is an alias of `control_print_unknownsrhside`. Use `-yes` to write one file per primary dof, with nodal coordinates and the corresponding `node_rhside` value. The record is useful for inspecting equation residuals and reactions.

## Syntax
```
control_print_dof_rhside <control_index> <-yes|-no>
```

## Parameters
| Parameter | Meaning |
|---|---|
| `control_index` | Integer control index used as the output-file suffix. |
| `-yes` | Write right-hand-side files. |
| `-no` | Do not write output. This is also the effect of omitting the record. |

## Example
The example writes files such as `velx_rhside.20` and `vely_rhside.20`.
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
element_group 1 0
group_type 0 -materi
group_materi_memory 0 -total_linear
group_materi_elasti_young 0 1000
group_materi_elasti_poisson 0 0.3
group_materi_density 0 1
bounda_unknown 0 -ra 1 2 -ra -velx -vely
bounda_unknown 1 -ra 3 4 -ra -vely
bounda_time 0 0 0 1 0
bounda_time 1 0 0 1 0
control_timestep 20 0.1 0.1
control_print_dof_rhside 20 -yes
end_data
```

## Output
Each file is named `<dof_label>_rhside.<control_index>` and contains the nodal coordinates followed by the assembled right-hand-side value. `control_print_filter` at the same index restricts the printed nodes.

## Notes
Only `-yes` activates the writer; other values do not produce this output.

Record metadata is defined in `db_records.cc` `db_records_initialize()`. The alias is translated in `database.cc` `db_number()`, dispatched by `top.cc`, and written by `print_un.cc` `print_unknownsrhside()`.

## Differences with the Professional version
None known.
