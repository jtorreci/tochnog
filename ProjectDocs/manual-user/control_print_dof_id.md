# control_print_dof_id

`control_print_dof_id` controls the original-node-number column in `control_print_dof` files.

**Status:** complete

## Description
The default `-yes` appends the original node number to every coordinate and dof line. Set `-no` to omit that column.

## Syntax
```
control_print_dof_id <control_index> <-yes|-no>
```

## Parameters
| Parameter | Meaning |
|---|---|
| `control_index` | Integer control index of the parent `control_print_dof`. |
| `-yes` | Append the original node number. This is the default. |
| `-no` | Omit the original node number. |

## Example
The example explicitly enables the node-number column in the files with suffix `20`.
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
control_print_dof 20 -separate_index
control_print_dof_id 20 -yes
end_data
```

## Output
With `-yes`, the last column is the original node number. With `-no`, the line ends after the coordinate or dof value.

## Notes
Any value other than `-yes` or `-no` is an error.

Record metadata is defined in `db_records.cc` `db_records_initialize()`. The option is read in `print_hi.cc` `print_dof()`.

## Differences with the Professional version
The GNU default includes the node number, while the Professional default omits it; see [DOF-ID-DEFAULT](../DIVERGENCES-PROFESSIONAL.md).

## See also
[control_print_dof](control_print_dof.md)
