# control_mesh_change_element_group

Assigns a new element group to every element in a selected group.

**Status:** complete

## Description

Use this record to change material or other group-dependent properties without changing the mesh connectivity. An element without an `element_group` record counts as group 0, so it is selected when `group_from` is 0; the run then stops with `Error detected for data item : element_group`, because the new group cannot be written for an element that has no group record. Give every element an `element_group` record before changing a group.

## Syntax

```
control_mesh_change_element_group index group_from group_to
```

## Parameters

| Parameter | Meaning |
|---|---|
| `index` | Integer control index at which the change is applied. |
| `group_from` | Integer number of the group to change. |
| `group_to` | Integer group number assigned to the selected elements. |

Both group numbers are required; there is no default.

## Example

Move the two elements of a one-dimensional mesh from group 1 to group 0.

```tochnog
echo -no
number_of_space_dimensions 1
end_initia
node 1 0.
node 2 1.
node 3 2.
element 1 -bar2 1 2
element 2 -bar2 2 3
element_group 1 1
element_group 2 1
control_mesh_change_element_group 0 1 0
end_data
```

The output database stores both elements in group 0.

## Notes

The record contains exactly two integers. It is defined in `db_records.cc` and applied by `mesh_delete_keep()` in `delete.cc`.

## Differences with the Professional version

None known.
