# control_mesh_keep_element_group

Deletes every element whose group is not explicitly listed.

**Status:** complete

## Description

Use this record to retain selected material or element groups. Elements without an `element_group` record belong to group 0 and are retained only when group 0 is listed.

## Syntax

```
control_mesh_keep_element_group index group_0 [group_1 ...]
```

## Parameters

| Parameter | Meaning |
|---|---|
| `index` | Integer control index at which the selection is applied. |
| `group_n` | Integer number of an element group to retain. At least one group is required. |

There is no default group list.

## Example

Keep group 1 and delete the element in group 2.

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
element_group 2 2
control_mesh_keep_element_group 0 1
end_data
```

Element 1 remains and element 2 is deleted.

## Notes

The variable-length integer list is defined in `db_records.cc`; `mesh_delete_keep()` in `delete.cc` applies it.

## Differences with the Professional version

None known.
