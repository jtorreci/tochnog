# geometry_node_type

Selects which node coordinates the check of a geometry uses.

**Status:** complete

## Description

`geometry_node_type` is an option of the geometry with the same index. It decides which position of a node is compared with that geometry when the program tests whether a node lies on it. Three positions can be chosen:

- the current node coordinates, so the check follows a moving mesh;
- the start coordinates of the node, so the check keeps using the original geometry;
- the current node coordinates plus the nodal displacements.

The record overrides, for its geometry, the position requested by the calling record. Without it, the caller's coordinate choice is kept. The geometry-presence prints use the start coordinates by default unless `print_node_geometry_present_node_type` or `print_element_geometry_present_node_type` selects another position for all geometries.

The record acts on every test of a node against the geometry: boundary conditions, loads, mesh refinement and deletion regions, mesh merging and the geometry present records. A test of a coordinate that has no node, such as a post point or the average coordinate of an element, uses the given coordinate and is not changed.

## Syntax

```
geometry_point 5 2.5 0. 1.e-6
geometry_node_type 5 -node
```

## Parameters

| Parameter | Meaning |
|---|---|
| `index` | Integer geometry index: the same index as the geometry entity or geometry set that is checked. |
| `node_type` | `-node`: the current node coordinates. `-node_start_refined`: the start coordinates of the node. `-plus_displacement`: the current node coordinates plus the nodal displacements. Without the record, the caller's coordinate type is used. |

- The record holds one integer keyword value after the index (`db_records.cc`).
- `-plus_displacement` adds the displacement degrees of freedom to the current coordinates; in a model without displacement degrees of freedom the current node coordinates are used.
- In a geometry set each member keeps its own record.
- Another keyword value is not rejected when the input is read; the run then stops at the first geometry check with a data error.

## Example

```tochnog
echo -no
number_of_space_dimensions 2
materi_velocity
materi_strain_total
materi_stress
end_initia
node 1 0. 0.
node 2 1. 0.
node 3 1. 1.
node 4 0. 1.
element 1 -quad4 1 2 3 4
group_type 0 -materi
group_materi_elasti_young 0 1000.
group_materi_elasti_poisson 0 0.
mesh -follow_material -follow_material
bounda_dof 0 -node 1 -velx -vely
bounda_dof 1 -node 4 -velx -vely
bounda_dof 2 -node 2 -velx
bounda_time 2 0. 1. 100. 1.
bounda_dof 3 -node 3 -velx
bounda_time 3 0. 1. 100. 1.
geometry_point 5 2.5 0. 1.e-6
geometry_node_type 5 -node
print_node_geometry_present -yes
control_timestep 0 0.5 2.
end_data
```

The mesh follows the material: nodes 2 and 3 move to the right with velocity 1. The fixed point at x = 2.5 lies on the path of node 2. With `-node` the last step sees node 2 at its current position and `node_geometry_present` reports node 2 on `-geometry_point 5`; with `-node_start_refined` the point lies on no start position and the record stays empty.

## Output

The record writes nothing of its own. It changes which nodes a geometry selects, and so the values of `node_geometry_present`, `element_geometry_present` and of the records that use the geometry.

## Notes

- `geometry()` in `geometry.cc` reads `geometry_node_type` for the geometry index being tested and re-reads the node coordinates when the selected position differs from the one of the caller. The keyword value is stored in the record like any other keyword value and used as the coordinate record (`node` or `node_start_refined`).
- The companion record `geometry_projection_type index [-project_exact | -project_inside]` has the same index and sets what "on the geometry" means for an entity with an edge and an interior, such as a circle, an ellipse, a cylinder or a sphere: `-project_exact` (the default) accepts points within the tolerance of the edge, `-project_inside` accepts everything inside the entity. The delete and cut records already use the filled interior by default; `geometry_projection_type` overrides the choice for its geometry. It has no page of its own.
- Both records apply to node tests only; tests at a coordinate without a node are not affected.

## Differences with the Professional version

- The GNU accepts `-plus_displacement`; the Professional rejects the word. The default and `-node` agree with the Professional: [EGP-PLUS-DISP](../DIVERGENCES-PROFESSIONAL.md#egp-plus-disp).
- The companion `geometry_projection_type -project_inside` selects the filled interior in the GNU, while the Professional tests the edge only with every value of its projection records: [DELETE-PROJECTION-TYPE](../DIVERGENCES-PROFESSIONAL.md#delete-projection-type).

## See also

- [node_geometry_present](node_geometry_present.md)
- [element_geometry_present](element_geometry_present.md)
- [geometry_options_2026](geometry_options_2026.md)

## History

The record and its companion came with the geometry presence family on 2026-09-05; `-plus_displacement` was registered as a keyword value on 2026-11-02.
