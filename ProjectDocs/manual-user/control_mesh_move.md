# control_mesh_move

Moves all nodes of the mesh by a constant plus a linear function of their current coordinates.

**Status:** complete

## Description

`control_mesh_move` repositions every node of the model. The number of nodes and elements does not change; only the node coordinates and their start-refined coordinates move. The record describes an affine transformation: per space direction a constant part and a linear combination of the current coordinates. It is useful to shift, stretch, shear or reposition an existing mesh without generating it again.

For each space direction `d` the new coordinate is

```
new_d = old_d + c_d + l_dx*x + l_dy*y + l_dz*z
```

with the old coordinates `x`, `y` and `z`. The coefficients are given as one block per direction in model dimensions: a 1D model takes one block of two values, a 2D model two blocks of three values, a 3D model three blocks of four values. A block that is not complete in the record is not read, so the directions it would affect stay where they are.

The record acts once per control index, on the first step of that index, also when the same index carries a multi-step `control_timestep`. On the same index it runs after `control_mesh_copy` and before `control_mesh_switch` and `control_mesh_mirror`.

## Syntax

```
control_mesh_move index c_x l_xx
control_mesh_move index c_x l_xx l_xy c_y l_yx l_yy
control_mesh_move index c_x l_xx l_xy l_xz c_y l_yx l_yy l_yz c_z l_zx l_zy l_zz
```

The three lines are the 1D, 2D and 3D form of the record, one block of `ndim + 1` values per space direction. The record is a variable-length record of real values after the index (`db_records.cc`).

## Parameters

| Parameter | Meaning |
|---|---|
| `index` | Integer control index at which the nodes are moved. |
| `c_d` | Constant part added to coordinate `d`. |
| `l_dj` | Linear coefficient of the current coordinate `j` added to coordinate `d`. |

In a 1D model the record is `index c_x l_xx`; in a 2D model `index c_x l_xx l_xy c_y l_yx l_yy`; in a 3D model `index c_x l_xx l_xy l_xz c_y l_yx l_yy l_yz c_z l_zx l_zy l_zz`. Coefficients that the record does not give are zero, and a model without the record is not moved.

## Example

```tochnog
echo -no
number_of_space_dimensions 2
end_initia
node 1 0. 0.
node 2 1. 0.
node 3 0. 1.
node 4 1. 1.
element 1 -quad4 1 2 3 4
control_mesh_move 0 2. 0. 0. -1. 0. 0.
end_data
```

Every node moves two units in x and minus one unit in y: node 1 ends at (2, -1) and node 2 at (3, -1), while the element keeps its nodes and its shape.

## Notes

- `mesh_move()` in `mesh.cc` implements the record; `step_start()` in `top.cc` calls it on the first step of the control index.
- The transformation is applied to the node coordinates and, when the node has them, to the coordinates of `node_start_refined`, so the reference geometry moves with the nodes.
- The linear part acts on the current coordinates of each node, so a model with a non-zero `l_dj` is sheared or scaled, not only shifted.
- The same index may carry other one-shot mesh records; they act in the order `control_mesh_macro`, `control_mesh_copy`, `control_mesh_move`, `control_mesh_switch`, `control_mesh_mirror`.

## Differences with the Professional version

- The GNU moves the node coordinates and `node_start_refined`, once per control index. The Professional leaves the nodes in place and only sets `node_start_refined` to the moved coordinates: [C46b](../DIVERGENCES-PROFESSIONAL.md#c46b). The GNU follows the Professional manual section 6.217.

## See also

- [control_mesh_once_per_control](control_mesh_once_per_control.md)
- [control_mesh_switch](control_mesh_switch.md)

## History

The once-per-control rule and the aligned order of the one-shot mesh records came with F4 T8 (2026-10-10).
