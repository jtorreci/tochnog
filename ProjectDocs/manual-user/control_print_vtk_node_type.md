# control_print_vtk_node_type

Selects which node coordinates a vtk file writes in its `POINTS` block.

**Status:** Professional alias

## Description

`control_print_vtk_node_type` is the name the Professional manual of 2026
gives to the record that the GNU stores under the name
`control_print_vtk_node_method`. The input parser accepts both spellings
and keeps the values under the GNU name, so a database file shows
`control_print_vtk_node_method`. The list of renamed records is in
[names_2026_aliases](names_2026_aliases.md).

The record has the index of the `control_print_vtk` record whose files it
steers. It chooses the coordinates written for every node in the `POINTS`
block of those files:

- `-node`: the stored coordinates of the node;
- `-node_start_refined`: the coordinates the node had in the start mesh
  after the refinement of the mesh, that is the position the material
  particle occupied at the start of the calculation (the default);
- `-node_deformed_mesh`: the stored coordinates plus the nodal
  displacement. The field is only written when `materi_displacement` is
  initialised.

The global record `print_vtk_node_type` gives the default of the control
record; the control record of an index overrules it for that index.

## Syntax

```
control_print_vtk_node_type <index> <node_type>
```

## Parameters

| Parameter | Meaning |
|---|---|
| `<index>` | Index of the `control_print_vtk` record whose files are steered. |
| `<node_type>` | `-node` (stored coordinates), `-node_start_refined` (default) or `-node_deformed_mesh` (stored coordinates plus the nodal displacement). |

## Example

A unit square with a prescribed velocity on the right edge, written as a
vtk file whose points are the deformed positions:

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
bounda_time 1 0 0 1 0
bounda_time 2 0 0 1 0
bounda_time 3 0 0 1 0
control_timestep 0 1 1
control_print_vtk 0 -yes
control_print_vtk_node_type 0 -node_deformed_mesh
end_data
```

The file `t2.vtk` holds the `POINTS` block with the node coordinates
increased by the nodal displacement in the x direction.

## Output

The selected coordinates appear in the `POINTS` block of the vtk file. The
field names and the rest of the layout are described in
[control_print_vtk](control_print_vtk.md).

## Notes

- The default `-node_start_refined` falls back to the stored coordinates
  when the node has no refined start position, so a mesh without
  refinement gives the same file as `-node`.
- `-node_deformed_mesh` needs `materi_displacement`; without it the stored
  coordinates are written.

## Differences with the Professional version

No known differences.

## See also

- [control_print_vtk](control_print_vtk.md)
- [control_print_vtk_node_method](control_print_vtk_node_method.md)
- [print_vtk_node_type](print_vtk_node_type.md)
- [names_2026_aliases](names_2026_aliases.md)
