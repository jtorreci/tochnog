# print_gmsh_node_type

Selects the node coordinates that a gmsh file writes in its `$Nodes` block.

**Status:** complete

## Description

`print_gmsh_node_type <method>` sets the coordinates used for the nodes of
every gmsh file. It is the global default of the record
`control_print_gmsh_node_method <index> <method>`; a control record at the
index of a `control_print_gmsh` print overrules it for that print. The
record is read by `print_gmsh()` in `print_gm.cc`.

The three values are:

- `-node` (default): the stored node coordinates (the `node` records);
- `-node_start_refined`: the `node_start_refined` coordinates where a node
  has them, and the stored coordinates otherwise;
- `-node_deformed_mesh`: the stored coordinates plus the nodal displacement.
  This only has an effect in a model that has `materi_displacement`; without
  it the stored coordinates are written.

The names of the records follow the 2026 manual: the GNU stores the control
record as `control_print_gmsh_node_method` and accepts the spelling
[control_print_gmsh_node_type](control_print_gmsh_node_type.md) for it; the
older spelling `print_gmsh_node_method` is accepted for this global record.
All spellings are mapped in `database.cc` and keep their values under one
record.

## Syntax

```
print_gmsh_node_type -node
print_gmsh_node_type -node_start_refined
print_gmsh_node_type -node_deformed_mesh
```

The record is global and takes no index. With a control record:

```
control_print_gmsh_node_method <index> <method>
```

The index is the one of the `control_print_gmsh` record whose files are
steered; the end-of-run file of
[print_gmsh_calculation](print_gmsh_calculation.md) uses the global record
only.

## Parameters

| Parameter | Meaning |
| --- | --- |
| `-node` | Stored node coordinates (default). |
| `-node_start_refined` | `node_start_refined` coordinates where they exist, stored coordinates otherwise. |
| `-node_deformed_mesh` | Stored coordinates plus the nodal displacement, when `materi_displacement` is active. |

## Example

The same elastic model with one nonzero prescribed velocity, so that the
deformed mesh differs from the stored mesh:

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
group_materi_elasti_young 0 1
group_materi_elasti_poisson 0 0
group_materi_memory 0 -total_linear
bounda_dof 0 1 -velx
bounda_dof 1 3 -velx
bounda_dof 2 1 -vely
bounda_dof 3 2 -vely
bounda_time 0 0 0 1 0
bounda_time 1 0 0 1 1
bounda_time 2 0 0 1 0
bounda_time 3 0 0 1 0
control_timestep 0 1 1
control_print_gmsh 0 -yes
print_gmsh_node_type -node_deformed_mesh
end_data
```

Look at the `$Nodes` block of `example1.msh`: node 2 has
`x = 1.333333333333e+00`, whereas the `node` record of that node is
`x = 1`. With the default `-node` the block would hold the stored
coordinates.

## Notes

- The mesh is written once per file, at the first print into it, so the
  method acts whenever `$Nodes` is written; later prints into the same file
  add result blocks only.
- The `VECTORS coord` field of a vtk file is not affected by this record; it
  always holds the stored coordinates (see
  [print_vtk_coord](print_vtk_coord.md)).

## Differences with the Professional version

No known differences.

## See also

- [control_print_gmsh](control_print_gmsh.md)
- [control_print_gmsh_node_type](control_print_gmsh_node_type.md)
- [print_gmsh_dummy](print_gmsh_dummy.md)
- [print_gmsh_calculation](print_gmsh_calculation.md)
- [print_vtk_node_type](print_vtk_node_type.md)

## History

The switch and the gmsh node-coordinate selection were added with the gmsh
writer; the control record name follows the 2026 manual, the older
`*_node_method` spelling stays accepted.
