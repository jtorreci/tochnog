# control_mesh_extrude_element

Selects the prism type generated when `-tria6` elements are extruded.

**Status:** complete

## Description

By default, each extruded `-tria6` becomes an 18-node prism with base, middle, and top triangles. The `-prism12` option omits the middle triangle and generates a 12-node prism. Other element types are not changed by this option.

## Syntax

```
control_mesh_extrude index coordinate_0 coordinate_1 [coordinate_2 ...]
control_mesh_extrude_element index element_name
```

Both records must use the same control index.

## Parameters

| Parameter | Meaning |
|---|---|
| `index` | Integer control index of the extrusion. |
| `element_name` | `-prism18` or `-prism12`. The default is `-prism18`; any other value is an input error. |

## Example

Extrude a quadratic triangle as a 12-node prism.

```tochnog
echo -no
number_of_space_dimensions 3
end_initia
node 1 0. 0. 0.
node 2 0.5 0. 0.
node 3 1. 0. 0.
node 4 0.25 0.5 0.
node 5 0.5 1. 0.
node 6 0. 1. 0.
element 1 -tria6 1 2 3 4 5 6
control_mesh_extrude 0 0. 1.
control_mesh_extrude_element 0 -prism12
end_data
```

The output element is a `-prism12` with six nodes on each of the z = 0 and z = 1 planes.

## Notes

If the mesh also contains `-quad9`, `-prism12` is replaced by `-prism18` so that the triangular faces remain conforming with the generated `-hex27` elements. The record is defined in `db_records.cc`; `mesh_extrude()` in `mesh.cc` reads it.

## Differences with the Professional version

- Invalid element names are rejected by the GNU version but treated as `-prism18` by the Professional version: [EXTRUDE-ELEMENT-NAME](../DIVERGENCES-PROFESSIONAL.md#extrude-element-name).
- Mixed meshes with `-tria6` and linear elements differ when `-prism18` is selected or defaulted: [EXTRUDE-ELEMENT-MIXED](../DIVERGENCES-PROFESSIONAL.md#extrude-element-mixed).

## See also

- [control_mesh_extrude](control_mesh_extrude.md)
- [prism12](prism12.md)
- [prism18](prism18.md)
