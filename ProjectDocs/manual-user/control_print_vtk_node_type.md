# control_print_vtk_node_type

Selects which node coordinates a vtk file writes in its `POINTS` block.

**Status:** Professional alias

## Description

`control_print_vtk_node_type` is the name the Professional manual of 2026
gives to the record that the GNU stores under the name
`control_print_vtk_node_method`. `db_number()` in `database.cc` maps the
2026 spelling onto the GNU record, and the value is read by `print_vtk()` in
`print_vt.cc`; a database file therefore shows
`control_print_vtk_node_method`. The list of renamed records is in
[names_2026_aliases](names_2026_aliases.md).

The record has the index of the `control_print_vtk` record whose files it
steers, so it can only be given with a `control_print_vtk` at the same index
(`data_required` in `db_records.cc`). It chooses the coordinates written
for every node in the `POINTS` block of those files:

- `-node`: the stored coordinates of the node;
- `-node_start_refined`: the `node_start_refined` coordinates, the stored
  coordinates when the node has none (the default);
- `-node_deformed_mesh`: the stored coordinates plus the nodal
  displacement. The displacement is added only when `materi_displacement`
  is initialised.

The global record `print_vtk_node_type` gives the default of the control
record; the control record of an index overrules it for that index.

## Syntax

```
control_print_vtk_node_type <index> <node_type>
```

## Parameters

| Parameter | Meaning |
|---|---|
| `<index>` | Index of the `control_print_vtk` record whose files are steered (required). |
| `<node_type>` | `-node` (stored coordinates), `-node_start_refined` (default) or `-node_deformed_mesh` (stored coordinates plus the nodal displacement). |

## Example

A unit square whose right edge is moved by 1 in x, written as a vtk file
whose points are the deformed positions:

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
bounda_dof 0 1 3 -velx
bounda_time 0 0 0 1 0
bounda_dof 1 2 4 -velx
bounda_time 1 0 1 1 1
bounda_dof 2 1 2 -vely
bounda_time 2 0 0 1 0
control_timestep 0 1 1
control_print_vtk 0 -yes
control_print_vtk_node_type 0 -node_deformed_mesh
end_data
```

The file `example1.vtk` holds the `POINTS` block with the node coordinates
increased by the nodal displacement in the x direction: the two nodes of the
right edge have `x = 2`, while the `VECTORS coord` field still lists their
stored `x = 1`.

## Output

The selected coordinates appear in the `POINTS` block of the vtk file. The
field names and the rest of the layout are described in
[control_print_vtk](control_print_vtk.md).

## Notes

- The default `-node_start_refined` falls back to the stored coordinates
  when the node has no refined start position (`node_start_refined`), so a
  mesh without refinement gives the same file as `-node`.
- `-node_deformed_mesh` needs `materi_displacement`; without it the stored
  coordinates are written.

## Differences with the Professional version

No known differences.

## See also

- [control_print_vtk](control_print_vtk.md)
- [control_print_vtk_node_method](control_print_vtk_node_method.md)
- [print_vtk_node_type](print_vtk_node_type.md)
- [names_2026_aliases](names_2026_aliases.md)
