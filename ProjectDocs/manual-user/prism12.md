# prism12

The 12-node quadratic prism element `-prism12`: a quadratic triangle at each end, linear along the axis.

**Status:** complete

## Description

An element of type `-prism12` is a three-dimensional continuum element, a wedge, with six nodes on each of its two triangular end faces and no node between them. The interpolation is the product of the six-node triangle `-tria6` and a two-node line: quadratic in the triangle and linear along the axis. Use it for a quadratic two-dimensional mesh extruded over one layer, and for layers where the solution varies quadratically in the cross-section and slowly along the axis.

The 18-node [prism18](prism18.md) adds a middle triangle and is quadratic along the axis too; the 15-node [prism15](prism15.md) has its mid nodes on the vertical edges instead.

In a group with `group_interface -yes`, `-prism12` is the 12-node interface element; see [interface_prism12](interface_prism12.md). This page describes the continuum element.

`control_mesh_extrude_element -prism12` turns a `-tria6` mesh into `-prism12` elements (see [control_mesh_extrude_element](control_mesh_extrude_element.md)), and `control_mesh_convert -yes` turns an interface `-prism15` into a `-prism12` (see [control_mesh_convert](control_mesh_convert.md)).

## Syntax

```
element <ielem> -prism12 <node_1> ... <node_12>
```

The record is the `ELEMENT` record of `db_records.cc`: an integer record of variable length whose first value is the element type keyword and whose remaining values are the node numbers.

The twelve nodes are two triangular layers of six nodes. Each layer is in the node order of the `-tria6` triangle, corner, mid-edge, corner, mid-edge, mid-edge, corner:

- `node_1` to `node_6`: the bottom triangle, with the corners `node_1`, `node_3` and `node_6`; `node_2` is the mid node between `node_1` and `node_3`, `node_4` between `node_1` and `node_6`, and `node_5` between `node_3` and `node_6`.
- `node_7` to `node_12`: the top triangle in the same order, with `node_6+k` above `node_k`.

The shape functions are `N(6k+t) = h_t(L1, L2) l_k(zeta)` (`prism12_shape()` in `polynom.cc`): `h_t` are the six shape functions of the `-tria6` triangle (`tria6_shape()`), and `l_k` are the two linear functions of `zeta` in [-1, 1], `l_0 = (1 - zeta)/2` at the bottom and `l_1 = (1 + zeta)/2` at the top.

For a unit prism with the base corners (0,0), (1,0) and (0,1) and height 1:

```
node  1  0    0    0      node  7  0    0    1
node  2  0.5  0    0      node  8  0.5  0    1
node  3  1    0    0      node  9  1    0    1
node  4  0    0.5  0      node 10  0    0.5  1
node  5  0.5  0.5  0      node 11  0.5  0.5  1
node  6  0    1    0      node 12  0    1    1
element 1 -prism12 1 2 3 4 5 6 7 8 9 10 11 12
```

## Parameters

| Parameter | Meaning |
|---|---|
| `ielem` | Element number, from 1 on. |
| `-prism12` | Element type keyword. |
| `node_1 ... node_12` | The 12 node numbers, bottom triangle then top triangle, in the order above. |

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
node 7 0 0 1
node 8 0.5 0 1
node 9 1 0 1
node 10 0 0.5 1
node 11 0.5 0.5 1
node 12 0 1 1
element 1 -prism12 1 2 3 4 5 6 7 8 9 10 11 12
group_type 0 -materi
group_materi_elasti_young 0 1.
group_materi_elasti_poisson 0 0.
group_materi_memory 0 -total_linear
bounda_dof 1 -ra 1 2 3 4 5 6 -ra -velz
bounda_dof 2 -ra 1 -ra -velx -vely
bounda_dof 3 -ra 3 -ra -vely
bounda_dof 4 -ra 7 8 9 10 11 12 -ra -velz
bounda_time 1 0.
bounda_time 2 0.
bounda_time 3 0.
bounda_time 4 0. 0. 1. 0.001
control_timestep 1 1. 1.
target_item 0 -node_dof 11 -sigzz
target_value 0 0.001 1.e-9
end_data
```

With Young's modulus 1 the nodal stress is the uniform `sigzz = 0.001`; the target checks it at the top centre node 11, and the output database holds it in the `node_dof` record for every node.

## Notes

- Integration: 14 points, the 7-point degree-5 triangle rule of the `-tria6` element times two Gauss points in `zeta` (`-1/sqrt(3)` and `+1/sqrt(3)`), the triangle points running fastest. The rule is fixed: `group_integration_points` and `group_integration_method` do not change it. It integrates the volume of a prism exactly, also with curved edges.
- Nodal stresses: per element a least-squares affine field `1, x, y, z` through the integration-point stresses in physical coordinates, evaluated at the element nodes and averaged arithmetically over the elements that share the node (`recovery_fit_kind()` returns the physical linear fit, kind 1, in `miscel.cc`; see [nodal_stress_recovery](nodal_stress_recovery.md)).
- `post_point` and every interpolation through `point_el()` use the 12 shape functions: `point_el()` inverts the isoparametric map with a Newton iteration on `(L1, L2, zeta)` and calls `prism12_shape()` through `prism15_shape()` in `point_el.cc`.
- `control_print_vtk` writes the element as native VTK cell type 31 (VTK_QUADRATIC_LINEAR_WEDGE, 12 points): the six corners, then the three mid-edge nodes of each triangle (`print_vtk()` in `print_vt.cc`); see [control_print_vtk](control_print_vtk.md).
- The mesh tools take the two end faces and the three lateral faces of the element: [element_normal](element_normal.md) and `node_normal`, `node_boundary` and `element_boundary` through [mesh_boundary](mesh_boundary.md), a `mpc_element_group` master with the full quadratic shape functions (`mpc_prism_polish()` in `mpc.cc`, see [mpc_element_group](mpc_element_group.md)), and the face loads of every edge-load family (see [prism_face_loads](prism_face_loads.md)).
- `control_mesh_extrude_element -prism12` only produces `-prism12` when the mesh has no `-quad9`. With a `-quad9` in the mesh, every `-tria6` becomes a `-prism18` instead and the run prints a warning, so the mesh stays conforming with the `-hex27` elements made from the `-quad9` (see [control_mesh_extrude](control_mesh_extrude.md)).
- `control_mesh_refine_globally` stops with the element data error on a quadratic prism, and `control_mesh_split` has no rule for the quadratic prisms.
- The element is three-dimensional only: in another dimension `pol()` in `polynom.cc` stops with the element data error `db_error(ELEMENT, element)`.

## Differences with the Professional version

- Default integration: this program uses the 14 points of the 7-point triangle rule times two Gauss levels. On the same input the Professional stops with `Error detected for data item : element_intpnt_iso_coord` and runs only with `group_integration_points -minimal` (row `PRISM12-DEFAULT` in `DIVERGENCES-PROFESSIONAL.md`).
- `group_integration_points -minimal`: this program keeps the 14 points. The Professional uses 8 points (the 4-point triangle rule with a negative centroid weight times two levels); that rule gives an indefinite element stiffness, and a single fixed-base prism of height 0.2 stops in the Professional with `Error with pardiso solver.` (row `PRISM12-MINIMAL`).
- `post_point` and every interpolation through `point_el()`: this program interpolates with the 12 shape functions; the Professional gives other values in the interior of the element (row `PRISM12-POST-POINT`).
- `control_print_vtk`: this program writes the native 12-point cell of type 31; the Professional drops the cell (`CELLS 0 0`) (row `VTK-PRISM12`).
- Face loads on a lateral face: the loads here follow the face shape functions; the Professional loads a symmetric lateral face asymmetrically and not conservatively (row `C133-PRISM-LATERAL-FACE`).
- `node_normal` at the corner and edge nodes of the prism: this program uses the consistent face integrals; the Professional weights them differently (row `C133-PRISM-NODE-NORMAL`).
- The interface form of the element writes other nodal values in `element_dof`; see [interface_prism12](interface_prism12.md) (row `PRISM12-INTERFACE-NODAL`).

## See also

- [prism15](prism15.md) — the 15-node serendipity wedge.
- [prism18](prism18.md) — the 18-node wedge with a middle layer.
- [prism_face_loads](prism_face_loads.md)
- [interface_prism12](interface_prism12.md)
- [element_3d](element_3d.md)
- [control_mesh_extrude_element](control_mesh_extrude_element.md), [control_mesh_convert](control_mesh_convert.md)

## History

- Added with the layered prism work (`F5 T4 U9c`); the node order and the 14-point rule were checked against the Professional binary.
- The `-minimal` rule keeps the 14-point rule under the same owner decision as the 15-node and 18-node prisms (`C82`, `C132`).
