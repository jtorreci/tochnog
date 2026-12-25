# control_print_gid_element_group

`control_print_gid_element_group` restricts the GiD mesh and the GiD element results to the elements of the listed element groups.

**Status:** complete

## Description
The record lists element group numbers. An element belongs to the group of its `element_group` record, or to group `0` when it has none. With the record, the GiD writer writes only the elements of the listed groups: their mesh blocks in `<base>.flavia.msh` and their element results in `<base>.flavia.res`. Elements of other groups are left out. Without the record every group is written.

The coordinates of all nodes are still written, so nodal results such as `coord` stay complete for every node of the model. The record also applies to the element results of [control_print_gid_group](control_print_gid_group.md).

## Syntax
```
control_print_gid_element_group  index  group_0 group_1 ...
```
`index` is the control index of a `control_print_gid` record.

## Parameters
| Parameter | Meaning |
|---|---|
| `index` | Control index of the parent `control_print_gid`. |
| `group_i` | Integer element group number. Several numbers may be listed. |

## Example
The mixed model has element 1 in group 0, element 2 in group 1 and element 3 in group 2; the record keeps only group 1.
```tochnog
echo -no
number_of_space_dimensions 2
materi_velocity
materi_displacement
materi_stress
beam_rotation
condif_temperature
end_initia
node 1  0 0
node 2  1 0
node 3  1 1
node 4  0 1
node 5  2 0
node 6  3 0
element 1  -quad4 1 2 4 3
element 2  -truss_beam 2 5
element 3  -spring2 5 6
element_group 1 0
element_group 2 1
element_group 3 2
group_type 0  -materi -condif
group_materi_elasti_young 0 1.e3
group_materi_elasti_poisson 0 0.2
group_materi_memory 0 -total_linear
group_condif_conductivity 0 1.
group_type 1  -truss_beam
group_beam_young 1  1.0e3
group_beam_shear 1  1.0e3
group_beam_inertia 1  1. 1. 1.
group_beam_memory 1  -total_linear
group_truss_area 1  1.0
group_truss_elasti_young 1  1.0e3
group_truss_memory 1  -total_linear
group_type 2  -spring
group_spring_memory 2  -total_linear
group_spring_stiffness 2 100.
bounda_dof 0  1 -velx -vely
bounda_time 0 0.
bounda_dof 1  4 -velx
bounda_time 1 0.
bounda_dof 2  6 -velx -vely -rotz
bounda_time 2 0.
bounda_dof 4  1 -temp
bounda_time 4 1.
bounda_dof 5  6 -temp
bounda_time 5 0.
bounda_force 3  3 -vely
bounda_time 3  0. 1. 1. 1.
control_timestep 10  0.5 1.
control_print_gid 10 -yes
control_print_gid_group 10 -yes
control_print_gid_element_group 10 1
end_data
```

## Output
In `<base>.flavia.msh` only the mesh blocks of the listed groups, each with the coordinates of every node. In `<base>.flavia.res` the element results of those elements only, while the nodal results keep every node.

## Notes
The record metadata is defined in `db_records.cc` `db_records_initialize()`: type `INTEGER`, variable length (`DATA_ITEM_SIZE`, not fixed), class `CONTROL`, required parent `CONTROL_PRINT_GID`. `print_gi.cc` `print_gid_options_get()` reads the list with `print_option_list()` from `miscel.cc`; the global record name is unused, so there is no global form. `print_g6.cc` `print_gid_6()` calls `print_gi.cc` `print_gid_element_selected()`, which keeps an element only when its group number is in the list. Group numbers that match no element give empty results and no message.

## Differences with the Professional version
No known differences.

## See also
[control_print_gid_group](control_print_gid_group.md), [control_print_gid_element_mpc](control_print_gid_element_mpc.md), [print_gid_options](../manual-developer/print_gid_options.md)
