# print_vtk_node_type

Selects the node coordinates that a vtk file writes in its `POINTS` block.

**Status:** complete

## Description

`print_vtk_node_type <method>` sets the coordinates used for the nodes of
every vtk file. It is the global default of the record
`control_print_vtk_node_method <index> <method>`; a control record at the
index of a `control_print_vtk` print overrules it for that print. The record
is read by `print_vtk()` in `print_vt.cc`.

The three values are:

- `-node`: the stored node coordinates (the `node` records);
- `-node_start_refined` (default): the `node_start_refined` coordinates where
  a node has them, and the stored coordinates otherwise;
- `-node_deformed_mesh`: the stored coordinates plus the nodal displacement.
  This only has an effect in a model that has `materi_displacement`; without
  it the stored coordinates are written.

A model without mesh refinement has no `node_start_refined` record, so the
default `-node_start_refined` writes the stored coordinates in practice. The
field `VECTORS coord` is not affected by the method: it always holds the
stored coordinates (see [print_vtk_coord](print_vtk_coord.md)).

The names of the records follow the 2026 manual: the GNU stores the control
record as `control_print_vtk_node_method` and accepts the spelling
[control_print_vtk_node_type](control_print_vtk_node_type.md) for it; the
older spelling `print_vtk_node_method` is accepted for this global record.
All spellings are mapped in `database.cc` and keep their values under one
record.

## Syntax

```
print_vtk_node_type -node
print_vtk_node_type -node_start_refined
print_vtk_node_type -node_deformed_mesh
```

The record is global and takes no index. With a control record:

```
control_print_vtk_node_method <index> <method>
```

The index is the one of the `control_print_vtk` record whose files are
steered. The end-of-run file of
[print_vtk_calculation](print_vtk_calculation.md) uses the global record
only.

## Parameters

| Parameter | Meaning |
| --- | --- |
| `-node` | Stored node coordinates. |
| `-node_start_refined` | `node_start_refined` coordinates where they exist, stored coordinates otherwise (default). |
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
control_print_vtk 0 -yes
print_vtk_node_type -node_deformed_mesh
end_data
```

Look at the `POINTS 4 double` block of `example1.vtk`: the second node has
`x = 1.33333333333`, whereas the `node` record of that node is `x = 1`. The
`VECTORS coord` field further down still lists the stored `x = 1`.

## Notes

- With `-node_deformed_mesh` and no `materi_displacement` in the
  initialization part the stored coordinates are written.
- The `POINTS` block uses stored coordinates for components beyond
  `number_of_space_dimensions`: the missing components are written as `0.0`.

## Differences with the Professional version

No known differences. The default `-node_start_refined` writes the stored
coordinates when the model has no refined node coordinates, as the
Professional does.

## See also

- [control_print_vtk](control_print_vtk.md)
- [control_print_vtk_node_method](control_print_vtk_node_method.md)
- [control_print_vtk_node_type](control_print_vtk_node_type.md)
- [print_vtk_coord](print_vtk_coord.md)
- [print_gmsh_node_type](print_gmsh_node_type.md)

## History

The switch is the global default of `control_print_vtk_node_method`; the
`*_node_type` spellings follow the 2026 manual and are mapped onto the GNU
records.
