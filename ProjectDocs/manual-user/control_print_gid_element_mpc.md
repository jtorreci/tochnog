# control_print_gid_element_mpc

`control_print_gid_element_mpc` with `-no` keeps the elements that contain an mpc'd node out of the GiD mesh and results.

**Status:** complete

## Description
The default `-yes` writes every element. With `-no` an element is skipped when one of its nodes is the first node of an `mpc_node_number` record, that is, the slave node of the constraint. The element is then absent from the mesh in `<base>.flavia.msh` and its element results are absent from `<base>.flavia.res`. An element whose nodes are all master nodes of their constraints is written. The coordinates and the nodal results are not filtered: nodes are written as usual.

## Syntax
```
control_print_gid_element_mpc  index  switch
```
`index` is the control index of a `control_print_gid` record. The record has no global form.

## Parameters
| Parameter | Meaning |
| --- | --- |
| `index` | Control index of the parent `control_print_gid`. |
| `switch` | `-yes` (default): write every element. `-no`: skip elements with an mpc'd node. |

## Example
Node 7 is the slave node of an `mpc_node_number` record; with `-no`, elements 2 and 3, which contain node 7, are left out and only element 1 is written.
```tochnog
echo -no
number_of_space_dimensions 2
materi_velocity
materi_displacement
materi_stress
end_initia
node 1 0 0
node 2 1 0
node 3 2 0
node 4 3 0
node 5 0 1
node 6 1 1.3
node 7 2 0.8
node 8 3 1
element 1 -quad4 1 2 5 6
element 2 -quad4 2 3 6 7
element 3 -quad4 3 4 7 8
group_type 0 -materi
group_materi_elasti_young 0 1.e3
group_materi_elasti_poisson 0 0.2
group_materi_memory 0 -total_linear
bounda_dof 0 1 -velx -vely
bounda_dof 2 5 -velx -vely
bounda_time 2 0.
bounda_time 0 0.
bounda_force 1 8 -vely
bounda_time 1 1.
control_timestep 10 1. 1.
control_print_gid 10 -yes
mpc_node_number 0 7 -vely 6 -vely
control_print_gid_element_mpc 10 -no
end_data
```

## Output
`<base>.flavia.msh` holds only the mesh blocks of the elements that contain no mpc'd node, and `<base>.flavia.res` holds the element results of those elements only. The nodes and their nodal results are complete.

## Notes
The record metadata is defined in `db_records.cc` `db_records_initialize()`: type `INTEGER`, one value, class `CONTROL`, required parent `CONTROL_PRINT_GID`. `print_gi.cc` `print_gid_options_get()` reads it with `print_gid_control_value()` and, for `-no`, marks the print nodes that are the first node of an `mpc_node_number` record. `print_g6.cc` `print_gid_6()` calls `print_gi.cc` `print_gid_element_selected()`, which rejects an element with a marked node. Only the first node of an `mpc_node_number` record marks a node; see [mpc_node_number](mpc_node_number.md). A value other than `-yes` or `-no` stops the run with an input error at print time.

## Differences with the Professional version
No known differences.

## See also
[mpc_node_number](mpc_node_number.md), [control_print_gid_element_group](control_print_gid_element_group.md), [print_gid_options](../manual-developer/print_gid_options.md)
