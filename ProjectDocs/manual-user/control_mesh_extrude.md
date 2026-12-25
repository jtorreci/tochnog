# control_mesh_extrude

Extrudes a two-dimensional mesh into a stack of three-dimensional elements.

**Status:** complete

## Description

The input elements lie in a plane and are swept along the global y or z direction. Linear bars become `-quad4`, triangles become `-prism6`, quadrilaterals become `-hex8`, `-tria6` becomes `-prism18` by default, and `-quad9` becomes `-hex27`. Use this record to construct a solid mesh from a surface profile.

## Syntax

```
control_mesh_extrude index coordinate_0 [coordinate_1 ...]
control_mesh_extrude_n index divisions_0 [divisions_1 ...]
control_mesh_extrude_direction index direction
control_mesh_extrude_element_group_new index old_groups_and_new_groups
control_mesh_extrude_contact_spring_element_group_new index new_group_0 [new_group_1 ...]
control_mesh_extrude_contact_spring_element_group index old_group_0 [old_group_1 ...]
```

Only the first record is required. The model must have `number_of_space_dimensions 3`: the extrusion writes three coordinates for every new node, so a model with fewer space dimensions stops with `Length too small of : node`. The program does not check this itself.

## Parameters

| Parameter | Meaning |
|---|---|
| `index` | Integer control index shared by the extrusion options. |
| `coordinate_n` | Floating-point coordinates of the layer interfaces, in model length units. Two or more values define the initial plane and each subsequent plane. One value is a GNU extension that starts at coordinate 0. |
| `divisions_n` | Positive integer number of element layers in each coordinate interval. The default is 1 for every interval. Extra trailing values are ignored. |
| `direction` | `-z` by default; `-y` extrudes along y and moves the input y coordinate to z. |
| `old_groups_and_new_groups` | First the old group numbers, then one new group per old group and coordinate interval. A negative new group suppresses elements in that interval. Unlisted groups are retained. |
| `new_group_n` | Group for contact springs generated between the first and last planes. One value applies to all springs. |
| `old_group_n` | Restricts contact-spring generation to nodes attached to these old groups. It is used only when more than one `new_group_n` value is given; with a single new group the list is ignored and every node of the extruded elements gets a spring. |

## Example

Extrude one quadrilateral through two element layers from z = 0 to z = 1.

```tochnog
echo -no
number_of_space_dimensions 3
end_initia
node 1 0. 0. 0.
node 2 1. 0. 0.
node 3 0. 1. 0.
node 4 1. 1. 0.
element 1 -quad4 1 2 3 4
control_mesh_extrude 0 0. 1.
control_mesh_extrude_n 0 2
end_data
```

The result contains two `-hex8` elements and three node planes.

## Notes

The extrusion runs once at its own control index. Plane and element numbering follow the input node and element ordering. The records are defined in `db_records.cc`; `mesh_extrude()` in `mesh.cc` implements the operation.

## Differences with the Professional version

- One coordinate, invalid directions, and negative new groups have GNU-specific behavior: [EXTRUDE-INPUT-CHECKS](../DIVERGENCES-PROFESSIONAL.md#extrude-input-checks).
- Mixed quadratic and linear input meshes can produce different prism elements: [EXTRUDE-ELEMENT-MIXED](../DIVERGENCES-PROFESSIONAL.md#extrude-element-mixed).

## See also

- [control_mesh_extrude_element](control_mesh_extrude_element.md)
