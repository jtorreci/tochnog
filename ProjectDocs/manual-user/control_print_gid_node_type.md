# control_print_gid_node_type

`control_print_gid_node_type` chooses which node coordinates are written to the GiD mesh file.

**Status:** complete

## Description
The record changes only the coordinates of `<base>.flavia.msh`; the results in `<base>.flavia.res` are the same with every value. The three values are:

- `-node_start_refined`, the default: the `node_start_refined` coordinates of the node when the node has them, and the stored `node` coordinates otherwise.
- `-node`: the stored `node` coordinates.
- `-node_deformed_mesh`: the stored `node` coordinates plus the displacement of the print, when the model has the `materi_displacement` dof; without that dof the stored coordinates are written.

The mesh is written once, at the first GiD print, so with `-node_deformed_mesh` the coordinates show the displacement at that print. The global `print_gid_node_type` sets the same switch for all control indexes; a `control_print_gid_node_type` record overrules it for its own index.

## Syntax
```
control_print_gid_node_type  index  node_type
print_gid_node_type  node_type
```
`index` is the control index of a `control_print_gid` record. `print_gid_node_type` has no index.

## Parameters
| Parameter | Meaning |
| --- | --- |
| `index` | Control index of the parent `control_print_gid`. |
| `node_type` | `-node`, `-node_start_refined` (default) or `-node_deformed_mesh`. |

## Example
The model has the `materi_displacement` dof, so `-node_deformed_mesh` writes the displaced coordinates in `example1.flavia.msh`.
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
control_print_gid_node_type 10 -node_deformed_mesh
end_data
```

## Output
The `Coordinates` section of `<base>.flavia.msh` carries the selected node coordinates. The `.flavia.res` file is not affected.

## Notes
The record metadata is defined in `db_records.cc` `db_records_initialize()`: type `INTEGER`, one value, class `CONTROL`, required parent `CONTROL_PRINT_GID`; `print_gid_node_type` is the same record without index. `print_gi.cc` `print_gid_options_get()` reads both with `print_option()` from `miscel.cc`. `print_g6.cc` `print_coordinates()`, called from `print_gid_6()`, asks `print_gi.cc` `print_gid_node_coord()` for the coordinate of each node. A value other than the three listed stops the run with an input error at print time.

The `coord` result of [control_print_gid_coord](control_print_gid_coord.md) always holds the stored `node` coordinates, whatever this record sets.

## Differences with the Professional version
No known differences.

## See also
[control_print_gid_coord](control_print_gid_coord.md), [control_print_vtk_node_method](control_print_vtk_node_method.md), [print_gid_options](../manual-developer/print_gid_options.md)
