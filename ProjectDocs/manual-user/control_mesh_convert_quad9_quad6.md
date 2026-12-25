# control_mesh_convert_quad9_quad6

Converts nine-node quadrilaterals to six-node quadrilaterals that are quadratic in only one direction.

**Status:** complete

## Description

Use this record when a two-dimensional mesh needs quadratic interpolation along one isoparametric direction and linear interpolation along the other. Nodes that are no longer used by any element are deleted.

## Syntax

```
control_mesh_convert_quad9_quad6 index direction
```

## Parameters

| Parameter | Meaning |
|---|---|
| `index` | Integer control index at which the conversion is applied. |
| `direction` | `-x` removes the middle column of each `-quad9`; `-y` removes the middle row. No other value is accepted. |

The direction is required and has no default.

## Example

Remove the middle row of one `-quad9` element.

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
node 7 0. 2.
node 8 1. 2.
node 9 2. 2.
element 1 -quad9 1 2 3 4 5 6 7 8 9
control_mesh_convert_quad9_quad6 0 -y
end_data
```

The resulting element is `-quad6 1 2 3 7 8 9`; nodes 4, 5, and 6 are unused and are removed.

## Notes

The operation is idempotent and is checked at the start of each step. It has no effect outside a two-dimensional calculation. The record is defined in `db_records.cc`; `mesh_convert_quad9_quad6()` in `mesh.cc` implements it.

## Differences with the Professional version

- The GNU version rejects a continuum `-quad6` in a three-dimensional calculation, while the Professional version accepts it: [QUAD6-3D](../DIVERGENCES-PROFESSIONAL.md#quad6-3d).
