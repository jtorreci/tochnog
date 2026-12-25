# control_mesh_macro

Generates structured lines, blocks, circles, hollow cylinders, and spheres without separate node and element records.

**Status:** complete

## Description

A macro creates nodes and elements in one operation and assigns them to an element group. The companion parameter record gives the center, dimensions, radii, and angles required by the selected shape. Structured bar, rectangle, and brick meshes use tensor ordering, with x varying fastest.

## Syntax

```
control_mesh_macro index shape element_group shape_counts
control_mesh_macro_parameters index shape_parameters
control_mesh_macro_set_node_boundary index switch
```

The parameter record is required. The boundary switch is optional and defaults to `-yes`.

## Parameters

| Shape | `shape_counts` | `shape_parameters` |
|---|---|---|
| `-bar` | Node count along the line; minimum 2. | Center coordinate and line length. |
| `-rectangle` | Node counts along x and y; each at least 2. | Center x, center y, length x, length y. |
| `-brick` | Node counts along x, y, and z; each at least 2. | Center x, y, z and length x, y, z. |
| `-circle` | Nonnegative number of global h-refinement levels. | Center x, center y, and radius. |
| `-sphere` | Nonnegative number of global h-refinement levels. | Center x, y, z and radius. |
| `-circle_hollow` | Node counts through the thickness and around the circumference; each at least 2. | Center x, y; mean radius; thickness; start and end angles in degrees. |
| `-cylinder_hollow` | Node counts along the axis, through the thickness, and around the circumference; each at least 2. | Start-center x, y, z; end-center x, y, z; mean radius; thickness; start and end angles in degrees. |

`index` and `element_group` are integers. Coordinates, lengths, radii, and thicknesses use the model length unit. `control_mesh_macro_set_node_boundary` accepts `-yes` or `-no` and controls `node_boundary` on generated boundary nodes.

## Example

Generate a rectangle with three nodes in each direction.

```tochnog
echo -no
number_of_space_dimensions 2
end_initia
control_mesh_macro 0 -rectangle 0 3 3
control_mesh_macro_parameters 0 1. 1. 2. 2.
end_data
```

The macro generates four `-quad4` elements in group 0. Nodes 1, 2, and 3 lie on y = 0 with x coordinates 0, 1, and 2.

## Notes

Circle and sphere macros begin with four `-quad4` or eight `-hex8` elements and refine them inside the generated circular or spherical geometry. The records are defined in `db_records.cc`; `macro()` in `macro.cc` implements all shapes.

## Differences with the Professional version

None known.
