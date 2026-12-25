# control_mesh_merge_geometry

Restricts the node merging of `control_mesh_merge` to, or excludes it from, the nodes on the listed geometric entities.

**Status:** complete

## Description

`control_mesh_merge index -yes` merges nodes that coincide within a coordinate tolerance. Two companion records narrow that operation to a set of geometric entities. Both are read at the same control index as the `control_mesh_merge` record they qualify:

- `control_mesh_merge_geometry` merges only the nodes that lie on one of the listed entities. Nodes off all the listed entities keep their own node.
- `control_mesh_merge_geometry_not` leaves out the nodes that lie on one of the listed entities. Those nodes are never merged, each of them gets its own node.

An entity and its index form a pair; one record may hold several pairs. When both records are present, the excluded nodes stay excluded.

The typical use is a mesh of two blocks that is merged everywhere except along an interface where the two sides must keep separate nodes, so that the sides can be tied afterwards with `mpc_element_group` or a similar record.

## Syntax

```
control_mesh_merge_geometry     index geometry_entity geometry_index [geometry_entity geometry_index ...]
control_mesh_merge_geometry_not index geometry_entity geometry_index [geometry_entity geometry_index ...]
```

Both records hold pairs of integer values after the control index: the name of a geometry record with a leading hyphen, and the index of that geometry. The number of pairs is free.

## Parameters

| Parameter | Meaning |
|---|---|
| `index` | Integer control index of the `control_mesh_merge` record that the selection qualifies. |
| `geometry_entity` | Geometry record name with a leading hyphen, for example `-geometry_line`. |
| `geometry_index` | Integer index of that geometry record. |

Neither record has a default value; without them all nodes of the merge are candidates. Neither record is checked against the presence of a `control_mesh_merge` record, and both are ignored where `control_mesh_merge index -yes` is not active at the same index.

## Example

```tochnog
echo -no
number_of_space_dimensions 2
end_initia
node 1 0. 0.
node 2 1. 0.
node 3 1. 1.
node 4 0. 1.
element 1 -quad4 1 2 3 4
node 5 0. 1.
node 6 1. 1.
node 7 1. 2.
node 8 0. 2.
element 2 -quad4 5 6 7 8
geometry_line 1 0. 1. 1. 1. 1.e-6
control_mesh_merge 10 -yes
control_mesh_merge_geometry_not 10 -geometry_line 1
end_data
```

Nodes 5 and 6 coincide with nodes 4 and 3, but they lie on the excluded line, so they stay separate: the mesh keeps eight nodes and two elements. With `control_mesh_merge_geometry 10 -geometry_line 1` instead, nodes on the line merge and six nodes remain.

## Notes

- `merge()` in `merge.cc` implements both records. It runs in every step of `step_start()` in `top.cc`, after the data phase.
- A node counts as lying on an entity when `geometry()` in `geometry.cc` finds it with the exact projection on the `node_start_refined` coordinates, unless the geometry carries a `geometry_node_type` record of its own.
- Two mergeable nodes are merged when their distance is below the coordinate tolerance of `control_mesh_merge_epscoord` (default `EPS_COORD` in `tochnog.h`).
- The nodes of an excluded entity are kept as separate nodes even when they coincide exactly with another node.
- The older GNU spelling `control_mesh_merge_not` is accepted as the same record as `control_mesh_merge_geometry_not`, and the Professional spelling `control_mesh_merge_eps_coord` as the same record as `control_mesh_merge_epscoord`; both names are resolved in `db_number()` in `database.cc`.

## Differences with the Professional version

None known.

## See also

- [mpc_element_group](mpc_element_group.md)

## History

Added on 2026-09-02 against the Professional manual sections 6.214 and 6.215.
