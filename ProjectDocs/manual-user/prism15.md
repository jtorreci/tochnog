# prism15

The 15-node quadratic serendipity prism element `-prism15`: a quadratic triangle at each end with mid nodes on the vertical edges.

**Status:** complete

## Description

An element of type `-prism15` is a three-dimensional continuum element, a wedge, with fifteen nodes: six corners on the two triangular end faces, three mid-edge nodes on the vertical edges and six mid-edge nodes on the two triangles. It is the quadratic upgrade of the six-node `-prism6`. The polynomial space is the quadratic triangle times the quadratic line without the three side-face centre terms (the serendipity element): there are no nodes on the lateral faces apart from the vertical edge nodes.

The 18-node [prism18](prism18.md) adds those three side-face centres, and the 12-node [prism12](prism12.md) is linear along the axis.

Place the element in the data part like any other element, with `number_of_space_dimensions 3`. It works in the same calculations as the other continuum elements, with boundary conditions on nodes and geometries, gravity, `post_point`, `post_element_force`, `control_print_vtk` and the mesh tools listed under Notes.

## Syntax

```
element <ielem> -prism15 <node_1> ... <node_15>
```

The record is the `ELEMENT` record of `db_records.cc`: an integer record of variable length whose first value is the element type keyword and whose remaining values are the node numbers.

The node order is the one of the `pol()` branch for `-PRISM15` in `polynom.cc` (and of `prism15_shape()` in `point_el.cc`):

1. `node_1` to `node_3`: base triangle corners in the order of the `-tria3` triangle (`node_1` the `L1` corner, `node_2` the `L2` corner, `node_3` the `L3` corner).
2. `node_4` to `node_6`: top triangle corners in the same in-plane order, `node_4` above `node_1`, `node_5` above `node_2`, `node_6` above `node_3`.
3. `node_7` to `node_9`: mid nodes of the vertical edges, `node_7` above `node_1`, `node_8` above `node_2`, `node_9` above `node_3`.
4. `node_10` to `node_12`: mid-edge nodes of the base triangle on the edges 1-2, 2-3 and 3-1.
5. `node_13` to `node_15`: mid-edge nodes of the top triangle on the edges 4-5, 5-6 and 6-4.

In natural coordinates (`L1`, `L2` with `L3 = 1 - L1 - L2`, and `zeta` in [-1, 1]) the shape functions are:

- base corners: `N = L_i (1 - zeta)(2 L_i - 2 - zeta)/2`
- top corners: `N = L_i (1 + zeta)(2 L_i - 2 + zeta)/2`
- vertical mid nodes: `N = L_i (1 - zeta^2)`
- base edge mid nodes: `N = 2 L_i L_j (1 - zeta)`
- top edge mid nodes: `N = 2 L_i L_j (1 + zeta)`

For a unit prism with the base corners (0,0), (1,0) and (0,1) and height 1:

```
node  1  0    0    0
node  2  1    0    0
node  3  0    1    0
node  4  0    0    1
node  5  1    0    1
node  6  0    1    1
node  7  0    0    0.5
node  8  1    0    0.5
node  9  0    1    0.5
node 10  0.5  0    0
node 11  0.5  0.5  0
node 12  0    0.5  0
node 13  0.5  0    1
node 14  0.5  0.5  1
node 15  0    0.5  1
element 1 -prism15 1 2 3 4 5 6 7 8 9 10 11 12 13 14 15
```

## Parameters

| Parameter | Meaning |
|---|---|
| `ielem` | Element number, from 1 on. |
| `-prism15` | Element type keyword. |
| `node_1 ... node_15` | The 15 node numbers in the order above: base corners, top corners, vertical mid nodes, base mid-edge nodes, top mid-edge nodes. |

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
node 2 1 0 0
node 3 0 1 0
node 4 0 0 1
node 5 1 0 1
node 6 0 1 1
node 7 0 0 0.5
node 8 1 0 0.5
node 9 0 1 0.5
node 10 0.5 0 0
node 11 0.5 0.5 0
node 12 0 0.5 0
node 13 0.5 0 1
node 14 0.5 0.5 1
node 15 0 0.5 1
element 1 -prism15 1 2 3 4 5 6 7 8 9 10 11 12 13 14 15
group_type 0 -materi
group_materi_elasti_young 0 1.
group_materi_elasti_poisson 0 0.
group_materi_memory 0 -total_linear
bounda_dof 1 -ra 1 2 3 10 11 12 -ra -velz
bounda_dof 2 -ra 1 -ra -velx -vely
bounda_dof 3 -ra 3 -ra -vely
bounda_dof 4 -ra 4 5 6 13 14 15 -ra -velz
bounda_time 1 0.
bounda_time 2 0.
bounda_time 3 0.
bounda_time 4 0. 0. 1. 0.001
control_timestep 1 1. 1.
target_item 0 -node_dof 14 -sigzz
target_value 0 0.001 1.e-9
end_data
```

With Young's modulus 1 the nodal stress is the uniform `sigzz = 0.001`; the target checks it at the top mid-edge node 14, and the output database holds it in the `node_dof` record for every node.

## Notes

- Integration: 21 points, the 7-point degree-5 triangle rule times three Gauss points in `zeta` (`-sqrt(0.6)`, 0 and `+sqrt(0.6)`, weights 5/9, 8/9 and 5/9), the triangle points running fastest. The triangle rule uses the centroid (weight 9/80) and the permutations of `(a, a, b)` and `(c, c, d)` with `a = (6 + sqrt(15))/21`, `b = (9 - 2 sqrt(15))/21`, `c = (6 - sqrt(15))/21` and `d = (9 + 2 sqrt(15))/21` (weights `(155 + sqrt(15))/2400` and `(155 - sqrt(15))/2400`). The rule is fixed: `group_integration_points` and `group_integration_method` do not change it.
- Nodal stresses: per element a least-squares affine field `1, x, y, z` through the 21 integration-point stresses in physical coordinates, evaluated at the element nodes and averaged arithmetically over the elements that share the node (`recovery_fit_kind()` returns the physical linear fit, kind 1, in `miscel.cc`; see [nodal_stress_recovery](nodal_stress_recovery.md)).
- `post_point` and every interpolation through `point_el()` use the 15 shape functions: `point_el()` inverts the isoparametric map with a Newton iteration on `(L1, L2, zeta)` and `prism15_shape()` in `point_el.cc` evaluates the serendipity functions.
- `control_print_vtk` writes the element as native VTK cell type 26 (VTK_QUADRATIC_WEDGE, 15 points): corners, mid-edge nodes of the base, mid-edge nodes of the top, vertical mid nodes (`print_vtk()` in `print_vt.cc`); see [control_print_vtk](control_print_vtk.md).
- The mesh tools take the two end faces and the three lateral faces of the element: [element_normal](element_normal.md) and `node_normal`, `node_boundary` and `element_boundary` through [mesh_boundary](mesh_boundary.md), a `mpc_element_group` master with the full quadratic shape functions (`mpc_prism_polish()` in `mpc.cc`, see [mpc_element_group](mpc_element_group.md)), and the face loads of every edge-load family (see [prism_face_loads](prism_face_loads.md)).
- `control_mesh_convert -yes` turns a continuum `-prism15` into a `-prism18` by adding the three side-face centre nodes, which are shared by coordinates with a neighbouring element that has the same face; an interface `-prism15` becomes a `-prism12` (see [control_mesh_convert](control_mesh_convert.md)).
- `control_mesh_refine_globally` stops with the element data error on a quadratic prism, and `control_mesh_split` has no rule for the quadratic prisms.

## Differences with the Professional version

- `group_integration_points -minimal`: this program keeps the 21-point rule. The Professional uses 8 points (the 4-point triangle rule with a negative centroid weight times two levels); that rule gives an indefinite element stiffness (three negative eigenvalues on a distorted prism), so the 21 positive points are kept on purpose (row `C82` in `DIVERGENCES-PROFESSIONAL.md`).
- `control_mesh_map -yes`: this program maps a `-prism15` to a `-prism6` of its six corner nodes; the Professional writes a `-prism6` with one corner left out and another one repeated, which is a degenerate element (row `MESH-MAP-PRISM15`).
- `control_print_vtk`: this program writes the native 15-point cell of type 26; the Professional writes the six corners as a linear wedge of type 13 (row `VTK-QUAD6-PRISM15`).
- Face loads on a lateral face: the loads here follow the serendipity face shape functions, with the corners taking -A/12 and the mid-edge nodes A/3 on a flat face of area A; the Professional loads a symmetric lateral face asymmetrically (row `C133-PRISM-LATERAL-FACE`).
- `node_normal` at the corner and edge nodes of the prism: this program uses the consistent face integrals; the Professional weights them differently (row `C133-PRISM-NODE-NORMAL`).

## See also

- [prism12](prism12.md) — the 12-node wedge, linear along the axis.
- [prism18](prism18.md) — the 18-node wedge with the side-face centres and a middle layer.
- [prism_face_loads](prism_face_loads.md)
- [element_3d](element_3d.md)
- [control_mesh_convert](control_mesh_convert.md), [control_mesh_map](control_mesh_map.md)

## History

- Added as the 15-node quadratic prism with the node order and the 21-point rule measured from the Professional binary (`C67`).
- The triangle rule was corrected to the degree-5 rule after two points were found wrong; the `-minimal` rule is the deliberate divergence `C82`.
