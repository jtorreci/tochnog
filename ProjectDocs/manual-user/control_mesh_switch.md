# control_mesh_switch

Exchanges coordinates of the mesh nodes, or puts the coordinate axes of the mesh in a new order.

**Status:** complete

## Description

`control_mesh_switch` renames the coordinate axes of all nodes of the mesh. Element connectivity and element data do not change. It is useful to reorient a model without generating it again, for example to interchange x and y of a mesh that was built in the other plane.

Two forms are read from the same record:

- Two axis names exchange those two axes, also in a three-dimensional model. `control_mesh_switch 0 -x -y` interchanges x and y, `-x -z` interchanges x and z, and `-x -x` changes nothing.
- As many axis names as the model has space dimensions give the new order of the axes. The name at position i is the old axis that supplies the new coordinate i: `control_mesh_switch 0 -y -x` in two dimensions gives the new x the old y values and the new y the old x values, the same exchange as the two-entry form. A permutation in this form is a GNU extension.

The record acts once per control index, on its first step, also when the same index carries a multi-step `control_timestep` ([control_mesh_once_per_control](control_mesh_once_per_control.md)). On the same index it runs after `control_mesh_move` and before `control_mesh_mirror`. The current coordinates and the start coordinates of every node are switched.

## Syntax

```
control_mesh_switch index axis_0 axis_1
control_mesh_switch index axis_0 axis_1 ... axis_ndim-1
```

## Parameters

| Parameter | Meaning |
|---|---|
| `index` | Integer control index at which the coordinates are switched. |
| `axis_i` | Axis name `-x`, `-y` or `-z`. |

- The record is a variable-length list of integer axis names after the index (`db_records.cc`): `-x`, `-y` and `-z` are keyword values; at most `DATA_ITEM_SIZE` (190) values fit in a record.
- With exactly two entries in a two- or three-dimensional model the two named axes are exchanged; in a two-dimensional model the names must be `-x` or `-y`.
- With any other number of entries the entries are the new axis order; every axis of the model (x and y in two dimensions, x, y and z in three dimensions) must appear once. Only the first entries up to the number of space dimensions are read.
- Errors, all of which stop the run: `Error: control_mesh_switch axes must be -x, -y or -z.` for a token that is not an axis name, `Error: control_mesh_switch must specify all axes.` when an axis of the model is missing, and `Error: control_mesh_switch axes must be a permutation.` when an axis is named twice.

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
control_mesh_switch 0 -y -x
end_data
```

The two axis names exchange x and y: node 2 moves from (1, 0) to (0, 1) and node 4 from (0, 1) to (1, 0), while the element keeps its nodes.

## Notes

- `mesh_switch()` in `mesh.cc` does the switch; `step_start()` in `top.cc` calls it on the first step of the control index.
- The switch also carries the rotated axes to the start coordinates of the nodes (`node_start_refined`), so the reference geometry stays consistent with the current mesh.

## Differences with the Professional version

- The GNU switches the start coordinates of the nodes together with the current coordinates; the Professional switches the current coordinates only: [C46e](../DIVERGENCES-PROFESSIONAL.md#c46e).
- Three axis names in a three-dimensional model are read as the new axis order, a GNU extension; the Professional refuses a third entry: [SWITCH-PERM](../DIVERGENCES-PROFESSIONAL.md#switch-perm).

## See also

- [control_mesh_rotate_angle](control_mesh_rotate_angle.md)
- [control_mesh_move](control_mesh_move.md)
- [control_mesh_mirror](control_mesh_mirror.md)
- [control_mesh_once_per_control](control_mesh_once_per_control.md)

## History

The two-entry exchange rule and the once-per-control rule came with F4 T8 (2026-10-10); before, the entries were always the new axis order.
