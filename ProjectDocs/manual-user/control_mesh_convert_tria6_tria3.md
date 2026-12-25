# control_mesh_convert_tria6_tria3

Converts six-node triangles to three-node triangles.

**Status:** complete

## Description

Use this record to replace quadratic triangles by their corner-node linear triangles. Mid-side nodes that are not used by another remaining element are deleted.

## Syntax

```
control_mesh_convert_tria6_tria3 index switch
```

## Parameters

| Parameter | Meaning |
|---|---|
| `index` | Integer control index at which the conversion is applied. |
| `switch` | `-yes` converts every `-tria6`; any other value leaves the mesh unchanged. |

The switch is required and has no default.

## Example

Convert one quadratic triangle.

```tochnog
echo -no
number_of_space_dimensions 2
end_initia
node 1 0. 0.
node 2 0.5 0.
node 3 1. 0.
node 4 0.25 0.5
node 5 0.5 1.
node 6 0. 1.
element 1 -tria6 1 2 3 4 5 6
control_mesh_convert_tria6_tria3 0 -yes
end_data
```

The resulting element is `-tria3 1 3 6`, using the three corner nodes of the original element.

## Notes

The operation is idempotent and is checked at the start of each step. The record is defined in `db_records.cc`; `mesh_convert_tria6_tria3()` in `mesh.cc` implements it.

## Differences with the Professional version

None known.
