# control_mesh_keep_element

Deletes every element except those explicitly listed.

**Status:** complete

## Description

Use this record to reduce a mesh to selected elements. All active elements whose numbers are absent from the list are deleted at the specified control index.

## Syntax

```
control_mesh_keep_element index element_0 [element_1 ...]
```

## Parameters

| Parameter | Meaning |
|---|---|
| `index` | Integer control index at which the selection is applied. |
| `element_n` | Integer number of an element to retain. At least one number is required. |

There is no default element list.

## Example

Keep only the second element of a two-element bar.

```tochnog
echo -no
number_of_space_dimensions 1
end_initia
node 1 0.
node 2 1.
node 3 2.
element 1 -bar2 1 2
element 2 -bar2 2 3
control_mesh_keep_element 0 2
end_data
```

Element 2 remains and element 1 is deleted.

## Notes

The variable-length integer list is defined in `db_records.cc`; `mesh_delete_keep()` in `delete.cc` applies it.

## Differences with the Professional version

None known.

## See also

- [control_mesh_delete_element](control_mesh_delete_element.md)
