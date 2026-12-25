# control_mesh_map

Switches the quadratic volume elements between their quadratic and linear form at a control index.

**Status:** complete

## Description

A large calculation is cheaper when it starts with linear elements and continues with quadratic elements. `control_mesh_map index -yes` maps the mesh once, when the control loop enters that index, and switches the element form as the mesh allows:

- When the mesh holds quadratic volume elements, each `-hex27`, `-tet10` and `-prism15` becomes the linear element of its corner nodes (`-hex8`, `-tet4`, `-prism6`) and the quadratic element is kept in the database. A calculation with the linear elements can follow.
- When no such quadratic element is in the mesh, every linear element that still matches the linear form of its kept quadratic element becomes that quadratic element again. Mid nodes that were deleted are created again with their stored coordinates, and a mid node that another element still uses keeps its own dofs. Every mid node gets the linear solution of the corner nodes, interpolated with the linear shape functions (edge mid node: mean of the two edge corners; `-hex27` face centre: mean of four corners; `-hex27` body centre: mean of eight), for every node dof. The elements then start from these nodal values.

Every further map toggles again. The direction is decided for the whole mesh: as long as any active element has a quadratic form that can be mapped, the pass maps to linear and elements that already carry a kept quadratic element are skipped. Element types that are not in the list above (`-hex8`, `-tet4`, `-prism6`, `-prism12`, `-prism18`, `-quad9`, `-tria6`, trusses, beams, ...) are left as they are.

The map runs once per control index, also at an index without a `control_timestep`, after `mesh_convert_quad8`, `mesh_convert_hex20`, `mesh_convert_tria6_tria3` and `extrude` have run at that index. A `-hex20` is converted to `-hex27` at the start of every step before the map, so it maps to `-hex8` and returns as `-hex27`.

## Syntax

```
control_mesh_map index switch
```

## Parameters

| Parameter | Meaning |
|---|---|
| `index` | Integer control index at which the mesh is mapped. |
| `switch` | `-yes` maps the mesh at this index. Any other value, and an absent record, leaves the mesh unchanged; there is no default map. |

The record holds one integer value after the index (`db_records.cc`).

## Example

```tochnog
echo -no
number_of_space_dimensions 3
materi_velocity
materi_displacement
materi_stress
end_initia
node 1 0 0 0
node 2 0.5 0 0
node 3 1 0 0
node 4 0.5 0.5 0
node 5 0 0.5 0
node 6 0 1 0
node 7 0 0 0.5
node 8 0.5 0 0.5
node 9 0 0.5 0.5
node 10 0 0 1
element 1 -tet10 1 2 3 4 5 6 7 8 9 10
bounda_dof 1 -all -velx -vely -velz
force_gravity 0 0 -10
group_type 0 -materi
group_materi_memory 0 -total_linear
group_materi_elasti_young 0 1000
group_materi_elasti_poisson 0 0.2
group_materi_density 0 1
control_mesh_map 10 -yes
control_timestep 20 1. 1.
control_mesh_map 40 -yes
control_timestep 50 1. 1.
end_data
```

The run computes once with the `-tet4` form of element 1 and then again with its `-tet10` form; the final database holds element 1 as `-tet10` again.

## Output

After a map the database carries, per mapped element, the record `element_map` (the quadratic element name and its node list) and the GNU record `element_map_node` (the coordinates of the quadratic element's nodes, current and start-refined coordinates).

## Notes

- `mesh_map()` in `mesh_map.cc` implements the record; it is called from `step_start()` in `top.cc`.
- A mapped element keeps its group, geometry and activity records. Its integration point data (integration point dofs, element dofs, right-hand-side, non-local and matrix records) are dropped and the integration point dofs are initialised again from the nodal values, as for a remeshed element.
- On a map to linear the mid nodes no longer used by any element are deleted by the mesh change, which every GNU mesh change performs; their coordinates are kept in `element_map_node` and the nodes are created again on the map back.
- On a map back, a mid node that another element still uses keeps its own dofs and is not interpolated.
- The quadratic results after a map back are not those of a run with quadratic elements only: the stresses of the linear solution are interpolated to the integration points and the quadratic calculation adds increments to them. Restart the quadratic calculation by hand when the plain quadratic answer is needed.
- The advice in the Professional manual to combine the map with `global_element_dof_apply -no` is not needed here: with the default `-yes` the integration point state is projected to the nodes once per map and the new integration points start from those nodal values, so the projection error enters once per map instead of once per step.

## Differences with the Professional version

- While the elements are linear the GNU deletes the mid nodes and creates them again on the map back from the stored coordinates; the Professional keeps them, unused, in its database: [MESH-MAP-MID-NODES](../DIVERGENCES-PROFESSIONAL.md#mesh-map-mid-nodes). The calculation results agree.
- `-tet10` and `-prism15`: the GNU takes the corner nodes of the element (positions 1 3 6 10 and 1 2 3 4 5 6 of the node list); the Professional selects positions 1 4 6 10 and 1 3 3 4 5 6, which include a mid node and repeat a node: [MESH-MAP-TET10](../DIVERGENCES-PROFESSIONAL.md#mesh-map-tet10) and [MESH-MAP-PRISM15](../DIVERGENCES-PROFESSIONAL.md#mesh-map-prism15).
- A `-hex20` returns as a `-hex27`, because the GNU converts every `-hex20` to `-hex27` before the map; the Professional restores the `-hex20`: [MESH-MAP-HEX20](../DIVERGENCES-PROFESSIONAL.md#mesh-map-hex20). The GNU has no native `-hex20` element.
- With `global_element_dof_apply -no` the GNU nodal projection drifts with the steps; the Professional and the GNU with the default `-yes` agree: [integration-point projection difference](../DIVERGENCES-PROFESSIONAL.md#c136-geda-no-nodal), see [global_element_dof_apply](global_element_dof_apply.md).

## See also

- [control_mesh_once_per_control](control_mesh_once_per_control.md)
- [global_element_dof_apply](global_element_dof_apply.md)

## History

Added in F5 T4 U9d (2026-11-11) against the Professional manual section 6.210. The consistent integration of quadratic sides closed the Professional ring example on 2026-11-29.
