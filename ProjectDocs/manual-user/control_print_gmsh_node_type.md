# control_print_gmsh_node_type

`control_print_gmsh_node_type` is the alias spelling of `control_print_gmsh_node_method` and selects the node coordinates written in Gmsh files.

**Status:** Professional alias

## Description
`control_print_gmsh_node_type` is not a separate record: `database.cc` `db_number()` maps this name to `CONTROL_PRINT_GMSH_NODE_METHOD`, the same record that `control_print_gmsh_node_method` names. Both spellings accept the same values and behave identically.

The record selects the coordinates of `$Nodes` in the files of [control_print_gmsh](control_print_gmsh.md):

- `-node`, the default: the stored `node` coordinates.
- `-node_start_refined`: the `node_start_refined` coordinates of a node when it has them, and the stored `node` coordinates otherwise.
- `-node_deformed_mesh`: the stored `node` coordinates plus the displacement of the print when the model has the `materi_displacement` dof; without that dof the stored coordinates are written.

The global [print_gmsh_node_type](print_gmsh_node_type.md) record sets the same option for all control indices; a `control_print_gmsh_node_type` or `control_print_gmsh_node_method` record overrules it for its own index. The mesh is written once when the `.msh` file is created, so `-node_deformed_mesh` shows the displacement at that print.

## Syntax
```
control_print_gmsh_node_type    <index>  <-node|-node_start_refined|-node_deformed_mesh>
control_print_gmsh_node_method  <index>  <-node|-node_start_refined|-node_deformed_mesh>
print_gmsh_node_type  <-node|-node_start_refined|-node_deformed_mesh>
```
`<index>` is the control index of a `control_print_gmsh` record. The two control names are aliases of one record; `print_gmsh_node_type` is the global default without index, and its older spelling `print_gmsh_node_method` is also accepted.

## Parameters
| Parameter | Meaning |
| --- | --- |
| `index` | Integer control index of the parent `control_print_gmsh` record. |
| `node_type` | `-node` (default), `-node_start_refined` or `-node_deformed_mesh`. |

## Example
The model has the `materi_displacement` dof. With the alias spelling `control_print_gmsh_node_type 0 -node_deformed_mesh`, the `$Nodes` block of `example1.msh` at the first print (t = 0.1) holds the displaced coordinate of node 2.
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
control_timestep 0 0.1 0.5
control_print_gmsh 0 -yes
control_print_gmsh_node_type 0 -node_deformed_mesh
end_data
```

## Output
The `$Nodes` block of `<base>.msh` carries the selected node coordinates. The result blocks are not changed by this record.

## Notes
Record metadata is defined in `db_records.cc` `db_records_initialize()` under the canonical name `control_print_gmsh_node_method` (`INTEGER`, one value, class `CONTROL`, variable length); `print_gmsh_node_type` is the global record without index. `database.cc` `db_number()` maps `control_print_gmsh_node_type` to `CONTROL_PRINT_GMSH_NODE_METHOD` and `print_gmsh_node_method` to `PRINT_GMSH_NODE_TYPE`.

`print_gm.cc` `print_gmsh()` reads the global and control records with `print_option()` from `miscel.cc`, defaulting to `-node`. A value other than the three listed leaves the stored `node` coordinates, as `-node`. The target user page `control_print_gmsh_node_method` is not present in this manual; the global record is documented in [print_gmsh_node_type](print_gmsh_node_type.md).

## Differences with the Professional version
None known.

## See also
[control_print_gmsh](control_print_gmsh.md), [print_gmsh_node_type](print_gmsh_node_type.md)
