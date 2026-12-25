# control_mesh_rotate_angle

Rotates the mesh in its plane about the z axis by an angle in degrees, or sets the sweep angle of a two-dimensional to three-dimensional sweep.

**Status:** complete

## Description

`control_mesh_rotate_angle` turns every node of the mesh about the z axis. The rotation is planar: the x and y coordinates are rotated together and a z coordinate is left unchanged. Element connectivity, element data and the number of nodes do not change. It is useful to orient a model that was built in another direction, for example to turn a mesh by 90 degrees.

The record does two different things:

- In a two-dimensional run whose control index also carries `control_mesh_rotate`, the record is the total sweep angle of the sweep into three dimensions ([control_mesh_rotate](control_mesh_rotate.md)). The default is 360 degrees and the angle must be more than 0 and at most 360.
- Without `control_mesh_rotate` at the same index, the record turns the current mesh in its plane. Both the current node coordinates (`node`) and the start coordinates (`node_start_refined`) are rotated.

The planar rotation is applied on every step of its control index, not once per control index: an index with a two-step `control_timestep` turns the mesh twice. Give the record its own control index, next to the timestep indices, when the mesh must turn exactly once.

## Syntax

```
control_mesh_rotate_angle index angle
```

The record holds one real value after the control index (`db_records.cc`).

## Parameters

| Parameter | Meaning |
|---|---|
| `index` | Integer control index at which the rotation is made. |
| `angle` | Real rotation angle in degrees, counter-clockwise about the z axis. In the sweep it must satisfy more than 0 and at most 360 degrees; the default sweep angle is 360. Alone it is not range-checked, so a negative value turns the mesh the other way. |

Without the record the mesh is not turned in its plane, and a sweep uses the full 360 degrees.

## Example

```tochnog
echo -no
number_of_space_dimensions 2
end_initia
node 1 0. 0.
node 2 1. 0.
node 3 1. 1.
node 4 0. 1.
element 1 -quad4 1 2 3 4
control_mesh_rotate_angle 10 90.
end_data
```

The mesh turns a quarter turn: node 2 moves from (1, 0) to about (0, 1) and node 3 from (1, 1) to (-1, 1), while the element keeps its four nodes.

## Notes

- `mesh_rotate_2d()` in `mesh.cc` performs the planar rotation; `step_start()` in `top.cc` reads the record and calls it on every step of the control index.
- `mesh_rotate_to_3d()` in `rotate3d.cc` reads the same record as the sweep angle when a two-dimensional run carries `control_mesh_rotate` at the same index; `step_start()` in `top.cc` then leaves the planar rotation out.
- The rotated coordinates are the current coordinates and, where the node has them, the start coordinates. The mesh is flagged as changed, so later mesh operations see the rotated positions.
- In a run with `number_of_space_dimensions 3` the record turns the x-y coordinates and keeps z; the three-dimensional form of `control_mesh_rotate` acts at the same index.
- The record has no data requirement in `db_records.cc`: it is accepted on any control index.

## Differences with the Professional version

- As the sweep angle of a two-dimensional to three-dimensional sweep the record agrees with the Professional, but the GNU continues in three dimensions with a complete generated input while the Professional keeps only the mesh and the nodal values: [C46c-ROTATE-SWEEP](../DIVERGENCES-PROFESSIONAL.md#c46c-rotate-sweep).

## See also

- [control_mesh_rotate](control_mesh_rotate.md)
- [control_mesh_switch](control_mesh_switch.md)
- [control_mesh_once_per_control](control_mesh_once_per_control.md)

## History

The one-record sweep-angle role came with the two-dimensional to three-dimensional sweep on 2026-11-29 (BACKLOG C46c).
