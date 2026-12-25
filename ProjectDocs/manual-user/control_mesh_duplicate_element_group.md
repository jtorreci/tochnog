# control_mesh_duplicate_element_group

Duplicates all elements in one group and assigns the copies to another group.

**Status:** complete

## Description

Each copy uses the same nodes as its source element and receives the source element data, except the integration-point state: `element_intpnt_dof`, `element_dof_initialised`, `element_dof` and `nonlocal_element_info` are created again from zero. Only the element number and the group change. This can be used to place different element formulations or group properties on the same connectivity.

## Syntax

```
control_mesh_duplicate_element_group index group_from group_to
```

## Parameters

| Parameter | Meaning |
|---|---|
| `index` | Integer control index at which the duplication is applied. |
| `group_from` | Integer group whose elements are copied. Elements without `element_group` belong to group 0. |
| `group_to` | Integer group assigned to the new elements. |

Both group numbers are required; there is no default.

## Example

Duplicate an element from group 1 into group 4.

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
control_mesh_duplicate_element_group 0 1 4
end_data
```

Element 3 is a copy of element 1, uses nodes 1 and 2, and belongs to group 4.

## Notes

Copies are numbered consecutively after the highest existing element number. The record is defined in `db_records.cc`; `mesh_duplicate_element_group()` in `delete.cc` performs the operation.

## Differences with the Professional version

- The GNU version copies all element records of a `-hex27`; the Professional version can stop with an assertion failure: [HEX27-COPY-ASSERT](../DIVERGENCES-PROFESSIONAL.md#hex27-copy-assert).
- Printed integration-point records of a copy can differ immediately after duplication: [INTPNT-DUPLICATE-PRINT](../DIVERGENCES-PROFESSIONAL.md#intpnt-duplicate-print).
