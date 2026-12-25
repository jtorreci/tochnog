# control_mesh_copy

Duplicates the complete mesh and translates the copy by a specified vector.

**Status:** complete

## Description

Every node and element is copied. The copied nodes retain their nodal data, and the copied elements retain their element and integration-point state. This is useful for constructing repeated layouts without generating each part separately.

## Syntax

```
control_mesh_copy index displacement_0 [displacement_1 [displacement_2]]
```

Supply exactly one displacement per space dimension.

## Parameters

| Parameter | Meaning |
|---|---|
| `index` | Integer control index at which the copy is made. |
| `displacement_0` | Floating-point translation of the copied nodes in the x direction. |
| `displacement_1` | Translation in the y direction; required in two and three dimensions. |
| `displacement_2` | Translation in the z direction; required in three dimensions. |

Displacements use the model length unit and have no default.

## Example

Copy a one-dimensional mesh two length units in the positive x direction.

```tochnog
echo -no
number_of_space_dimensions 1
end_initia
node 1 0.
node 2 1.
element 1 -bar2 1 2
control_mesh_copy 0 2.
end_data
```

The mesh then contains two elements and four nodes. The copied nodes have coordinates 2 and 3.

## Notes

The operation runs once at the first step of its control index. New node and element numbers are the old numbers plus the corresponding highest old number plus one. The record is defined in `db_records.cc`; `mesh_copy()` in `mesh.cc` performs the copy.

## Differences with the Professional version

None known.

## See also

- [control_mesh_once_per_control](control_mesh_once_per_control.md)
