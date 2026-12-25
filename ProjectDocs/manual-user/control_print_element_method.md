# control_print_element_method

`control_print_element_method` chooses middle-point or nodal output for supported element values.

**Status:** complete

## Description
`-middle` writes one line per element with mean nodal coordinates. `-node` writes values at element nodes. The parent `control_print_element` supports `-element_truss_force` and `-element_beam_moment`. The default method is `-middle`.

## Syntax
```
control_print_element_method <control_index> <-middle|-node>
```

## Parameters
| Parameter | Meaning |
|---|---|
| `control_index` | Integer control index of the parent `control_print_element`. |
| `-middle` | Write one line per element at its mean nodal coordinates. This is the default. |
| `-node` | For truss force, write one line per node. For beam moment, write the first half of the values at node 1 and the second half at node 2. |

## Example
The example prints truss force by element middle at index 20 and by node at index 21.
```tochnog
echo -no
number_of_space_dimensions 1
materi_velocity
materi_velocity_integrated
materi_stress
end_initia

bounda_time  0  0 0 100 0
bounda_unknown  0  1 -velx
control_print_element  20  -element_truss_force
control_print_element  21  -element_truss_force
control_print_element_method  20  -middle
control_print_element_method  21  -node
control_timestep  20  0.1 0.1
control_timestep  21  0.1 0.1
element  1  -truss 1 2
element  2  -truss 2 3
element_truss_force  1  0.123
element_truss_force  2  0.246
group_truss_area  0  1
group_truss_memory  0  -updated_without_rotation
group_truss_young  0  1
group_type  0  -truss
node  1  0
node  2  1
node  3  2
options_mesh   -follow_material
options_processors   1
options_stabilization   -static
node_dof  1  0 0 0 0 0 0 0 0
node_dof  2  0 0 0 0 0 0 0 0
node_dof  3  0 0 0 0 0 0 0 0
end_data
```

## Output
Each line contains coordinates followed by the selected element value. The output file suffix is the control index.

## Notes
Any method other than `-middle` or `-node` is an error.

Record metadata is defined in `db_records.cc` `db_records_initialize()`. The method is read in `print_el.cc` `print_element()`.

## Differences with the Professional version
None known.
