# control_mesh_renumber_offsets

The two renumbering offset records add offsets to element group and element geometry numbers when the mesh is renumbered.

**Status:** complete

## Description

`control_mesh_renumber index lowest_element lowest_node` numbers the active elements and nodes again from `lowest_element` and `lowest_node`. The two offset records of this page extend that operation: when one of them is present at the same control index, every active element also gets its `element_group` record, or its `element_geometry` record, increased by the given offset.

The offsets are useful when meshes are combined: two meshes whose elements carry the same group or geometry numbers can be renumbered apart, or the group and geometry numbers of a mesh can be moved into the range another mesh or a later record expects.

## Syntax

```
control_mesh_renumber                        index lowest_element lowest_node
control_mesh_renumber_element_group_offset    index offset
control_mesh_renumber_element_geometry_offset index offset
```

## Parameters

| Record | Values |
|---|---|
| `control_mesh_renumber` | Integer control index, then the lowest element number and the lowest node number to be used. A negative value stops the run with an input error for `control_mesh_renumber`. |
| `control_mesh_renumber_element_group_offset` | Integer control index and the offset added to every element group number. |
| `control_mesh_renumber_element_geometry_offset` | Integer control index and the offset added to every element geometry number. |

Each offset record has one integer value after the index (`db_records.cc`). Neither offset record has a default value: an element keeps its group and geometry numbers when the record is absent. An offset record can only be given at an index that also carries a `control_mesh_renumber` record; the input check reports an error otherwise, unless `check_combination -no` is given.

An element without an `element_group` or `element_geometry` record counts as 0, so it ends with the offset value itself.

## Example

```tochnog
echo -no
number_of_space_dimensions 2
end_initia
node 1 0. 0.
node 2 1. 0.
node 3 2. 0.
node 4 0. 1.
node 5 1. 1.
node 6 2. 1.
element 2 -quad4 1 2 4 5
element 5 -quad4 2 3 5 6
element 7 -quad4 2 3 5 6
element_group 5 1
element_group 7 2
element_geometry 5 3
control_mesh_renumber 10 1 1
control_mesh_renumber_element_group_offset 10 100
control_mesh_renumber_element_geometry_offset 10 7
end_data
```

The elements become element 1, 2 and 3. Element 1 had no `element_group` record and no `element_geometry` record and ends with group 100 and geometry 7; element 2 has group 101 and geometry 10; element 3 has group 102 and geometry 7.

## Notes

- `step_close()` in `top.cc` applies the offsets right after `renumbering()` in `renumber.cc`, on the renumbered active elements.
- The offset is added to the existing value; it is not a new absolute number. Other element records are not changed.
- The offset is applied once per step close of the control index, and each of the two records acts only when it is present.
- A group or geometry number that results from the offset is not checked; a negative offset can produce a negative number.

## Differences with the Professional version

None known.

## See also

- [control_mesh_duplicate_element_group](control_mesh_duplicate_element_group.md)

## History

Both offset records were added in F5 T4 U5c (2026-11-08) against the Professional manual sections 6.236 and 6.237.
