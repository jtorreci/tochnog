# prism18

The 18-node quadratic prism element `-prism18`: three quadratic triangles along the axis, one at the bottom, one in the middle and one at the top.

**Status:** complete

## Description

An element of type `-prism18` is a three-dimensional continuum element, a wedge, with three layers of six nodes each. The interpolation is the product of the six-node triangle `-tria6` and a three-node line: quadratic in the triangle and quadratic along the axis. Compared with the 15-node [prism15](prism15.md) it also has a node at the centre of each of the three lateral faces, the mid-edge nodes of the middle triangle; compared with the 12-node [prism12](prism12.md) it is quadratic along the axis.

`control_mesh_extrude_element` produces `-prism18` by default when it extrudes a `-tria6` mesh, and `control_mesh_convert -yes` turns a continuum `-prism15` into a `-prism18` (see [control_mesh_extrude_element](control_mesh_extrude_element.md) and [control_mesh_convert](control_mesh_convert.md)).

## Syntax

```
element <ielem> -prism18 <node_1> ... <node_18>
```

The record is the `ELEMENT` record of `db_records.cc`: an integer record of variable length whose first value is the element type keyword and whose remaining values are the node numbers.

The eighteen nodes are three triangular layers of six nodes. Each layer is in the node order of the `-tria6` triangle, corner, mid-edge, corner, mid-edge, mid-edge, corner:

- `node_1` to `node_6`: the bottom triangle, with the corners `node_1`, `node_3` and `node_6`; `node_2` is the mid node between `node_1` and `node_3`, `node_4` between `node_1` and `node_6`, and `node_5` between `node_3` and `node_6`.
- `node_7` to `node_12`: the middle triangle in the same order; the corners `node_7`, `node_9` and `node_12` are the mid nodes of the vertical edges, and `node_8`, `node_10` and `node_11` are the centres of the three lateral faces.
- `node_13` to `node_18`: the top triangle in the same order.

The shape functions are `N(6k+t) = h_t(L1, L2) l_k(zeta)` (`prism18_shape()` in `polynom.cc`): `h_t` are the six shape functions of the `-tria6` triangle (`tria6_shape()`), and `l_k` are the three quadratic Lagrange functions of `zeta` at the nodes -1 (bottom), 0 (middle) and +1 (top).

For a unit prism with the base corners (0,0), (1,0) and (0,1) and height 1:

```
node  1  0    0    0      node  7  0    0    0.5    node 13  0    0    1
node  2  0.5  0    0      node  8  0.5  0    0.5    node 14  0.5  0    1
node  3  1    0    0      node  9  1    0    0.5    node 15  1    0    1
node  4  0    0.5  0      node 10  0    0.5  0.5    node 16  0    0.5  1
node  5  0.5  0.5  0      node 11  0.5  0.5  0.5    node 17  0.5  0.5  1
node  6  0    1    0      node 12  0    1    0.5    node 18  0    1    1
element 1 -prism18 1 2 3 4 5 6 7 8 9 10 11 12 13 14 15 16 17 18
```

## Parameters

| Parameter | Meaning |
|---|---|
| `ielem` | Element number, from 1 on. |
| `-prism18` | Element type keyword. |
| `node_1 ... node_18` | The 18 node numbers, bottom, middle and top layer, in the order above. |

## Example

A unit prism with zero Poisson ratio. The bottom face is fixed in z and the top face is moved 0.001 in z in one step of length 1, which gives a uniform axial strain of 0.001:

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
node 4 0 0.5 0
node 5 0.5 0.5 0
node 6 0 1 0
node 7 0 0 0.5
node 8 0.5 0 0.5
node 9 1 0 0.5
node 10 0 0.5 0.5
node 11 0.5 0.5 0.5
node 12 0 1 0.5
node 13 0 0 1
node 14 0.5 0 1
node 15 1 0 1
node 16 0 0.5 1
node 17 0.5 0.5 1
node 18 0 1 1
element 1 -prism18 1 2 3 4 5 6 7 8 9 10 11 12 13 14 15 16 17 18
group_type 0 -materi
group_materi_elasti_young 0 1.
group_materi_elasti_poisson 0 0.
group_materi_memory 0 -total_linear
bounda_dof 1 -ra 1 2 3 4 5 6 -ra -velz
bounda_dof 2 -ra 1 -ra -velx -vely
bounda_dof 3 -ra 3 -ra -vely
bounda_dof 4 -ra 13 14 15 16 17 18 -ra -velz
bounda_time 1 0.
bounda_time 2 0.
bounda_time 3 0.
bounda_time 4 0. 0. 1. 0.001
control_timestep 1 1. 1.
target_item 0 -node_dof 17 -sigzz
target_value 0 0.001 1.e-9
end_data
```

With Young's modulus 1 the nodal stress is the uniform `sigzz = 0.001`; the target checks it at the top centre node 17, and the output database holds it in the `node_dof` record for every node.

## Notes

- Integration: 21 points, the 7-point degree-5 triangle rule times three Gauss points in `zeta` (`-sqrt(0.6)`, 0 and `+sqrt(0.6)`, weights 5/9, 8/9 and 5/9), the triangle points running fastest. The rule is fixed: `group_integration_points` and `group_integration_method` do not change it.
- Nodal stresses: per element a least-squares affine field `1, x, y, z` through the 21 integration-point stresses in physical coordinates, evaluated at the element nodes and averaged arithmetically over the elements that share the node (`recovery_fit_kind()` returns the physical linear fit, kind 1, in `miscel.cc`; see [nodal_stress_recovery](nodal_stress_recovery.md)).
- `post_point` and every interpolation through `point_el()` use the 18 shape functions: `point_el()` inverts the isoparametric map with a Newton iteration on `(L1, L2, zeta)` and calls `prism18_shape()` through `prism15_shape()` in `point_el.cc`.
- `control_print_vtk` writes the element as native VTK cell type 32 (VTK_BIQUADRATIC_QUADRATIC_WEDGE, 18 points): the corners, the mid-edge nodes and the side-face centres (`print_vtk()` in `print_vt.cc`); see [control_print_vtk](control_print_vtk.md).
- The mesh tools take the two end faces and the three lateral faces of the element: [element_normal](element_normal.md) and `node_normal`, `node_boundary` and `element_boundary` through [mesh_boundary](mesh_boundary.md), a `mpc_element_group` master with the full quadratic shape functions (`mpc_prism_polish()` in `mpc.cc`, see [mpc_element_group](mpc_element_group.md)), and the face loads of every edge-load family (see [prism_face_loads](prism_face_loads.md)).
- `control_mesh_refine_globally` stops with the element data error on a quadratic prism, and `control_mesh_split` has no rule for the quadratic prisms.

## Differences with the Professional version

- `group_integration_points -minimal`: this program keeps the 21 points. The Professional uses 8 points (the 4-point triangle rule with a negative centroid weight times two levels); that rule gives an indefinite element stiffness (six negative eigenvalues on a distorted prism), and a single fixed-base element stops in the Professional with `Error with pardiso solver.` (row `PRISM18-MINIMAL` in `DIVERGENCES-PROFESSIONAL.md`).
- `post_point` and every interpolation through `point_el()`: this program interpolates with the 18 shape functions; the Professional interpolates linearly between the corner nodes (row `PRISM18-POST-POINT`).
- `control_print_vtk`: this program writes the native 18-point cell of type 32; the Professional writes the six corners as a linear wedge of type 13 (row `VTK-PRISM18`).
- `mpc_element_group` with a prism master: this program uses the full quadratic shape functions of the face at machine precision; the Professional ties the node to the three corners of the face only (row `C133-PRISM-MPC-LINEAR`).
- `node_normal` at the corner and edge nodes of the prism: this program uses the consistent face integrals; the Professional weights them differently (row `C133-PRISM-NODE-NORMAL`).

## See also

- [prism12](prism12.md) — the 12-node wedge, linear along the axis.
- [prism15](prism15.md) — the 15-node serendipity wedge.
- [prism_face_loads](prism_face_loads.md)
- [element_3d](element_3d.md)
- [control_mesh_extrude_element](control_mesh_extrude_element.md), [control_mesh_convert](control_mesh_convert.md)

## History

- Added with the layered prism work (`F5 T4 U9b`); the node order and the 21-point rule were checked against the Professional binary.
- The `-minimal` rule keeps the 21-point rule by the owner decision `C132`, the same rule as the 15-node prism (`C82`).
