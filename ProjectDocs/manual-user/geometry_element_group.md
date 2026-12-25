# geometry_element_group

Restricts a geometry to nodes that are also nodes of elements of the listed element groups.

**Status:** complete

## Description

`geometry_element_group` is an option of the geometry with the same index. A node is in that geometry only when it lies in the geometry entity and is also a node of elements of the listed element groups. It is useful to apply a geometry to one part of a mesh, for example a boundary condition on the boundary of one material group or on the part of a line that belongs to one group.

The record is a node filter: it acts on every test of a node against the geometry, such as boundary conditions, the mesh refinement and deletion regions and `node_geometry_present`. A test of a coordinate without a node, for example a post point or the average coordinate of an element in `geometry_method -average`, has no element membership and is not filtered.

The groups of a node are the element groups of all active elements the node belongs to; an element without an `element_group` record counts as group 0. A node that belongs to no active element is not in the filtered geometry.

## Syntax

```
geometry_point 10 0. 0. 1.e20
geometry_element_group 10 1 2
geometry_element_group_method 10 -all
```

## Parameters

| Parameter | Meaning |
|---|---|
| `index` | Integer geometry index: the same index as the geometry entity or geometry set that is restricted. |
| `group_n` | Integer number of an element group. At least one value is needed; the record holds at most `DATA_ITEM_SIZE` (190) values (`db_records.cc`). |

The record is a variable-length list of integer element groups after the index. The attachment rule comes from [geometry_element_group_method](geometry_element_group_method.md) at the same index:

- with the default method (no method record), with `-any` and with `-only`, the node must belong to no element outside the listed groups, that is, every group of the node is listed;
- with `-all` the node must in addition belong to every listed group, so the groups of the node are exactly the listed groups.

When the geometry is a `geometry_set`, the filter of the first member that carries a `geometry_element_group` record decides for the whole set.

## Example

```tochnog
echo -no
number_of_space_dimensions 2
materi_velocity
materi_displacement
materi_stress
condif_temperature
end_initia
node 1 0. 0.
node 2 1. 0.
node 3 2. 0.
node 4 0. 1.
node 5 1. 1.
node 6 2. 1.
element 1 -quad4 1 2 5 4
element 2 -quad4 2 3 6 5
element_group 1 0
element_group 2 1
group_type 0 -materi -condif
group_type 1 -materi -condif
group_materi_elasti_young 0 1000.
group_materi_elasti_poisson 0 0.3
group_materi_memory 0 -total_linear
group_materi_elasti_young 1 1000.
group_materi_elasti_poisson 1 0.3
group_materi_memory 1 -total_linear
group_condif_density 0 1.
group_condif_capacity 0 1.
group_condif_conductivity 0 1.
group_condif_density 1 1.
group_condif_capacity 1 1.
group_condif_conductivity 1 1.
geometry_line 1 0. 1. 2. 1. 1.e-6
geometry_element_group 1 1
bounda_dof 0 -node 1 -temp
bounda_dof 1 -geometry_line 1 -temp
bounda_time 1 0. 10. 100. 10.
control_timestep 0 1. 1.
end_data
```

The line along y = 1 passes nodes 4, 5 and 6. Node 4 belongs to group 0 only, node 6 to group 1 only and node 5 to elements of both groups. With the filter on group 1 only node 6 is in the geometry, so node 6 gets temperature 10 while the temperature of the other nodes is interpolated.

## Notes

- The filter is applied inside `geometry()` in `geometry.cc`; the element groups of a node are collected by `node_attached_element_groups()` in `group.cc`, which scans the active elements.
- The filter runs after the geometry entity test and the other node options of the geometry, so a node must first pass those and then the group rule.
- The element group read for an element is the `element_group` record; the first value of the `element` record is the element type, not its group.
- The node filter costs one scan of the active elements per tested node; it only runs for geometries that carry the record.

## Differences with the Professional version

None known.

## See also

- [geometry_element_group_method](geometry_element_group_method.md)
- [geometry_options_2026](geometry_options_2026.md)
- [element_geometry_selection](element_geometry_selection.md)

## History

The record was added on 2026-09-04 in the keyword batch that closed the geometry and mesh part of the corpus (`merge2`, `force12`). The "no element outside the listed groups" rule for the default method reproduces the Professional binary behaviour measured on `merge2`.
