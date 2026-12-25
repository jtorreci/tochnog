# force_edge_projected

Projects a linear ground stress field on an element edge and applies the released load (the Terzaghi tunnel load).

**Status:** complete

## Description

`force_edge_projected` gives the initial ground stress as two linear stress fields and projects them on the element edges that lie in its geometry. The stress perpendicular to a surface of the excavation becomes a normal edge load and the stress parallel to it becomes a tangential shear, so the load simulates the release of the ground stress when the excavation is opened. It is used for tunnel and excavation models in which the initial stress field is known as a horizontal and a vertical component that vary linearly with position.

The record is read and applied in `area()` in `area.cc`; its definition is `FORCE_ELEMENT_EDGE_PROJECTED` in `db_records.cc`. A `force_edge_projected_...` companion record can be written with its Professional spelling, which the input parser translates to the `force_element_edge_projected_...` record, as described in [force_edge_volume_aliases](force_edge_volume_aliases.md).

## Syntax

```
force_edge_projected <index> <ph0> <phx> <phy> <pv0> <pvx> <pvy> <factor_normal> <factor_tangential> <vdx> <vdy>
force_edge_projected <index> <ph0> <phx> <phy> <phz> <pv0> <pvx> <pvy> <pvz> <factor_normal> <factor_tangential> <vdx> <vdy> <vdz> <tx> <ty> <tz>
force_edge_projected_geometry <index> <geometry_entity> <geometry_index>
```

The main record has a fixed length: ten values in 2D and sixteen values in 3D. In 2D the ten values are `ph0 phx phy pv0 pvx pvy factor_normal factor_tangential vdx vdy`. In 3D the sixteen values are `ph0 phx phy phz pv0 pvx pvy pvz factor_normal factor_tangential vdx vdy vdz tx ty tz`.

The `_geometry` record is required: its geometry selects the loaded sides. A side is loaded when all its nodes lie in the geometry, tested at the coordinates of the mesh before deformation.

## Parameters

| Parameter | Meaning |
|---|---|
| `index` | Index of the load; every companion record uses the same index. |
| `ph0`, `phx`, `phy`, `phz` | Horizontal ground stress (perpendicular to the tunnel axis): the value `ph0` at the origin and its gradient components, so `ph = ph0 + phx x + phy y (+ phz z)`. |
| `pv0`, `pvx`, `pvy`, `pvz` | Vertical ground stress (along the vertical direction): the value `pv0` at the origin and its gradient components, so `pv = pv0 + pvx x + pvy y (+ pvz z)`. |
| `factor_normal` | Multiplication factor of the radial (normal) component of the released load. |
| `factor_tangential` | Multiplication factor of the tangential shear component of the released load. |
| `vdx`, `vdy`, `vdz` | Direction of the vertical, usually downward such as `0. -1.` in 2D or `0. 0. -1.` in 3D. The vector is normalized; when it is zero, `(0, -1, 0)` is used. |
| `tx`, `ty`, `tz` | 3D only: direction of the tunnel axis; the horizontal direction is its cross product with the vertical direction. The vector is normalized; a degenerate pair stops the run with `Error: force_edge_projected tunnel/vertical directions degenerate.` |

## Example

A unit square of one `-quad4` element with `E = 1000` and `nu = 0`. The left edge and the bottom edge are loaded with `ph = 10` and `pv = 20`, a normal factor of 1 and no tangential factor, with the vertical direction `(0, -1)`. The right edge is held in x and the top edge in y, so the load produces a uniform stress state.

```tochnog
echo -no
number_of_space_dimensions 2
materi_velocity
materi_displacement
materi_stress
end_initia
node 1 0 0
node 2 1 0
node 3 0 1
node 4 1 1
element 1 -quad4 1 2 3 4
group_type 0 -materi
group_materi_elasti_young 0 1000.
group_materi_elasti_poisson 0 0.
group_materi_memory 0 -total_linear
geometry_line 1 0 0 0 1 1.e-5
geometry_line 2 0 0 1 0 1.e-5
bounda_dof 0 -ra 2 4 -ra -velx
bounda_dof 1 -ra 3 4 -ra -vely
force_edge_projected 1 10 0 0 20 0 0 1 0 0 -1
force_edge_projected_geometry 1 -geometry_line 1
force_edge_projected 2 10 0 0 20 0 0 1 0 0 -1
force_edge_projected_geometry 2 -geometry_line 2
post_point 1 0.5 0.5
target_item 1 -post_point_dof 1 -sigxx
target_value 1 10 0.1
target_item 2 -post_point_dof 1 -sigyy
target_value 2 20 0.2
control_timestep 0 0.1 0.1
end_data
```

Look at the `post_point_dof` line of the `.dbs` file: the vertical wall receives the horizontal stress `ph = 10` and the horizontal wall receives the vertical stress `pv = 20`.

```
post_point_dof  1  -0.05 -0.1 -0.005 -0.01 10 0 0 20 0 0
```

## Notes

### The released load

With the outward unit normal `n` of the side, the tangent `t`, the unit vertical vector `vd` and the unit horizontal vector `hd = tunnel x vd` (in 2D the out-of-plane direction times `vd`, that is `hd = (-vd_y, vd_x)`), the code computes

```
sig_n = ph (n.hd)^2 + pv (n.vd)^2
sig_t = ph (t.hd)(n.hd) + pv (t.vd)(n.vd)
load  = factor_normal * sig_n * n + factor_tangential * sig_t * t
```

- `ph` and `pv` are evaluated at the node coordinates of the side.
- The stress along the tunnel axis is not included.
- The tangent is the 2D rotation of the outward normal, `t = (-n_y, n_x, 0)`, in 3D too.
- The side load is distributed over the side nodes with the nodal weights of the side: the side length or area distributed uniformly for a linear side, and the consistent integrals of the side shape functions for a quadratic side.

### Companion records

All companion records have the same index as the main record and can only be used together with it (`check_combination`):

| Record | Meaning |
|---|---|
| `force_edge_projected_geometry` | Required. The geometry of the loaded sides, or, when the first value is positive, a list of node numbers. |
| `force_edge_projected_element` | Element numbers that may be loaded. |
| `force_edge_projected_element_group` | Element groups that may be loaded. |
| `force_edge_projected_element_side` | Pairs of an element number and a 1-based local side number. |
| `force_edge_projected_node` | Global node numbers; a side is loaded only when all its nodes are listed. |
| `force_edge_projected_element_node` | An element number followed by local node numbers, counted from 0 in the node order of the element. |
| `force_edge_projected_node_factor` | An element number followed by a multiplication factor per local node, the first factor for local node 0. |
| `force_edge_projected_factor` | Spatial polynomial factor, evaluated at the current node coordinates. |
| `force_edge_projected_time` | Time table of a multiplication factor, interpolated linearly and 0 outside the table. |
| `force_edge_projected_sine` | `start_time end_time freq_0 amp_0 ...`: harmonic multiplication factor between the two times. |

## Differences with the Professional version

No known differences.

## See also

- [force_edge_volume_aliases](force_edge_volume_aliases.md)
- [force_edge_diagram](force_edge_diagram.md)
- [force_element_edge_multi_linear_factor_x](force_element_edge_multi_linear_factor_x.md)
- [sine_load_layout](sine_load_layout.md)
- [post_point](post_point.md)
