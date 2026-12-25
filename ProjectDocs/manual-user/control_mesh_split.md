# control_mesh_split

Replaces the elements of the mesh by smaller elements of a simpler type.

**Status:** complete

## Description

`control_mesh_split index -yes` splits every active element of a supported type into smaller elements. It is useful to turn a mesh of quadrilaterals or hexahedra into triangles, tetrahedra or prisms, for example before a calculation on linear elements or after a mesh macro.

Supported element types and their split:

| Element | Becomes | New nodes |
|---|---|---|
| `-quad4` | 4 `-tria3` around a new centre node | 1 |
| `-quad9` | 4 `-tria6` | 4 |
| `-tria6` | 4 `-tria3` | none |
| `-hex8` | 12 `-tet4` around a new centre node, or 2 `-prism6` with `_element_to -prism6` | 1 for `-tet4`, none for `-prism6` |
| `-hex27` | 6 `-tet10` | none |

The new centre node of a `-quad4` or `-hex8` (and each new node of a `-quad9`) is the mean of the nodes it is made from, both for the current coordinates and for the start coordinates, and its node values are the corresponding means. Every new element takes over the element data of the old element (group, geometry and the other element records); the integration point state of the old element is not copied. After the split the nodes and elements are renumbered consecutively from 1.

The split is made in `step_close()` at the end of every step of its control index, also at a control index without `control_timestep`. A control index with a two-step `control_timestep` therefore splits twice: a `-quad4` or a `-hex8` is only split once because the `-tria3`, `-tet4` and `-prism6` results are not split again, while a `-quad9` gives `-tria6` in the first step and `-tria3` in the second. Put the record on a control index of its own when a mesh must be split exactly once. In one space dimension the record does nothing.

## Syntax

```
control_mesh_split              index switch
control_mesh_split_element_from index element_name
control_mesh_split_element_to   index element_name
control_mesh_split_only         index geometry_entity geometry_index
```

## Parameters

| Record | Parameter | Meaning |
|---|---|---|
| `control_mesh_split` | `switch` | `-no` leaves the mesh unchanged; every other value splits the mesh. |
| `control_mesh_split_element_from` | `element_name` | Split only the elements of this type (for example `-quad4`). Without the record every supported type is split. |
| `control_mesh_split_element_to` | `element_name` | Form of a `-hex8`: `-tet4` (default) or `-prism6`. For a `-hex27` only `-tet10` (default) is accepted. |
| `control_mesh_split_only` | `geometry_entity geometry_index` | Split only the elements whose nodes all lie in that geometry. |

- `index` is an integer control index. The three companion records are read at the index of the split that runs, so they carry the same index as `control_mesh_split`. `_element_from` and `_element_to` are only accepted on an index that also carries `control_mesh_split` (`db_records.cc` requires the parent record at the same index).
- `control_mesh_split` holds one integer value after the index; `_element_from` and `_element_to` hold one element name; `control_mesh_split_only` holds a geometry name and a geometry index (`db_records.cc`).
- A `_element_to` name other than `-tet4`, `-prism6` or `-tet10` stops the run with `Error: control_mesh_split_element_to must be -tet4 or -prism6 (hex8) or -tet10 (hex27).`
- For `_only` every node of an element is tested against the geometry with its start coordinates; a node without a start coordinate counts as inside. An element is split only when all its nodes are inside.
- The split patterns use the node order of the element: a `-quad4` gives `-tria3` (1 2 c), (2 4 c), (4 3 c), (3 1 c); a `-tria6` gives `-tria3` (1 2 4), (2 3 5), (4 5 6), (2 4 5); a `-hex8` with `_element_to -prism6` gives `-prism6` (1 2 3 5 6 7) and (2 4 3 6 8 7).

## Example

```tochnog
echo -no
number_of_space_dimensions 2
materi_velocity
materi_displacement
materi_stress
end_initia
node 1 0. 0.
node 2 1. 0.
node 3 1. 1.
node 4 0. 1.
element 1 -quad4 1 2 3 4
group_type 0 -materi
group_materi_elasti_young 0 1000.
group_materi_elasti_poisson 0 0.3
group_materi_memory 0 -total_linear
group_materi_density 0 1.
bounda_dof 0 -node 1 -velx -vely
bounda_dof 1 -node 4 -velx -vely
force_gravity 0. -10.
control_mesh_split 10 -yes
control_timestep 20 1. 1.
end_data
```

The control index 10 splits the `-quad4` before the calculation: the database holds four `-tria3` elements 1 to 4 and a new node 5 at (0.5, 0.5), all in group 0. The step at index 20 then solves on the triangles.

## Notes

- `mesh_split()` in `split.cc` makes the split; `step_close()` in `top.cc` reads `control_mesh_split` and then calls `renumbering()` in `renumber.cc`.
- An element of another type, and an element that fails the `_only` or `_element_from` test, is copied unchanged.
- The old nodes of an element are recreated with the same data; the new nodes take the node data that all their parent nodes share.

## Differences with the Professional version

- A `control_mesh_split_element_to` name other than `-tet4`, `-prism6` or `-tet10` is an input error in the GNU; the Professional ignores it and makes its default split: [SPLIT-INPUT-CHECKS](../DIVERGENCES-PROFESSIONAL.md#split-input-checks). The same row records that a `-hex27` cannot be split into `-prism18` here, because the GNU has no such element.
- In the database the GNU writes no `element_group` line for elements that keep the default group 0; the Professional writes it for every element: [DBS-DEFAULT-ELEMENT-GROUP](../DIVERGENCES-PROFESSIONAL.md#dbs-default-element-group).

## See also

- [control_mesh_convert](control_mesh_convert.md)
- [control_mesh_delete_element](control_mesh_delete_element.md)
- [control_mesh_once_per_control](control_mesh_once_per_control.md)

## History

`control_mesh_split_element_from`, `control_mesh_split_element_to -prism6` and the `-tria6` split were added on 2026-11-08 (F5 T4 U5b); before, a `-tria6` was not split.
