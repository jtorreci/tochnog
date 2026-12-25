# control_mesh_element_group_apply

Selects the element groups evaluated at a particular control index.

**Status:** complete

## Description

Use this record to activate only part of a model during a control block. Groups not selected by the record are skipped by the element calculations, and nodes belonging only to those groups are dormant. A control-index record takes precedence over the global `mesh_element_group_apply` selection.

## Syntax

```
control_mesh_element_group_apply index group_0 [group_1 ...]
```

## Parameters

| Parameter | Meaning |
|---|---|
| `index` | Integer control index to which the selection applies. |
| `group_n` | Integer element group to evaluate. At least one group is required. |

If neither this record nor `mesh_element_group_apply` is present, all groups are evaluated. There is no default list when the record is present.

## Example

Select group 1 for control index 0 while retaining the other group in the mesh.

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
control_mesh_element_group_apply 0 1
end_data
```

During calculations at control index 0, group 1 is evaluated and group 2 is skipped.

## Notes

The variable-length integer list is defined in `db_records.cc`; `element_group_applied()` in `group.cc` applies the selection.

## Differences with the Professional version

- The GNU version applies the selection at each control index as described in the manual; the Professional version has different index and deletion behavior: [MESH-EG-APPLY](../DIVERGENCES-PROFESSIONAL.md#mesh-eg-apply).

## See also

- [mesh_element_group_apply](mesh_element_group_apply.md)
