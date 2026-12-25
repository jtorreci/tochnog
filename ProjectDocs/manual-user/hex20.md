# hex20

The 20-node serendipity hexahedron; the program converts it to the 27-node Lagrange `-hex27` before the calculation.

**Status:** complete

## Description

`-hex20` is the conventional 20-node serendipity brick: 8 corner nodes and 12 mid-edge nodes, the element layout that most mesh generators and other programs write. This program has no 20-node solid routine. At the start of every step it converts each `-hex20` element into the 27-node Lagrange `-hex27` (`mesh_convert_hex20()` in `mesh.cc`), by adding the six face centres and the body centre to the element. The conversion is invisible in the input: you keep writing the 20-node record with its usual node order, and the calculation runs on the 27-node element.

The conversion is a deliberate improvement over a plain 20-node formulation, as with [quad8](quad8.md): the serendipity polynomial of a 20-node element lacks the interior terms of the complete quadratic polynomial, while the `-hex27` keeps the same corner and mid-edge nodes and adds the face and body centres, so the quadratic field is complete on the same mesh. The results agree with the Professional, which converts a `-hex20` mesh in the same way.

The new nodes are deduplicated by coordinates: two `-hex20` elements that share a face share one face centre node, so a stack of elements stays connected.

## Syntax

```
element <element> -hex20 <n1> <n2> ... <n20>
```

Twenty node numbers follow the element name, in the order below.

## Parameters

| Parameter | Meaning |
|---|---|
| `element` | Element number; this is the index of the record. |
| `-hex20` | Element name. |
| `n1` ... `n20` | Node numbers in the order of the table below. |

The 20 nodes of the `-hex20` record:

| Nodes | Place |
|---|---|
| 1 to 4 | Corners of the base plane: BL, BR, TL, TR |
| 5 to 8 | Corners of the top plane: BL, BR, TL, TR |
| 9 to 12 | Mid-edge nodes of the base plane: on the BL-BR edge, the BL-TL edge, the BR-TR edge, the TL-TR edge |
| 13 to 16 | Mid-edge nodes of the top plane, in the same order |
| 17 to 20 | Vertical mid-edge nodes: above BL, above BR, above TL, above TR |

The corner order is the one of the tensor grid of this program: the first corner is `(x0,y0,z0)`, the second `(x1,y0,z0)`, the third `(x0,y1,z0)`, the fourth `(x1,y1,z0)`, and the top plane repeats them at `z1`.

## Example

One `-hex20` element on the unit cube, compressed by 0.001 in the z direction with a Young modulus of 1000 and a Poisson ratio of 0. The `.dbs` file shows the converted element, which now has 27 nodes, and the 27 integration points of the converted `-hex27`.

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
node 4 1 1 0
node 5 0 0 1
node 6 1 0 1
node 7 0 1 1
node 8 1 1 1
node 9 0.5 0 0
node 10 0 0.5 0
node 11 1 0.5 0
node 12 0.5 1 0
node 13 0.5 0 1
node 14 0 0.5 1
node 15 1 0.5 1
node 16 0.5 1 1
node 17 0 0 0.5
node 18 1 0 0.5
node 19 0 1 0.5
node 20 1 1 0.5
element 1 -hex20 1 2 3 4 5 6 7 8 9 10 11 12 13 14 15 16 17 18 19 20
element_group 1 0
group_type 0 -materi
group_materi_elasti_young 0 1000.
group_materi_elasti_poisson 0 0.
bounda_dof 10 -ra 1 2 3 4 9 10 11 12 -ra -velz
bounda_time 10 0. 0. 100. 0.
bounda_dof 20 -all -velx -vely
bounda_time 20 0. 0. 100. 0.
bounda_dof 21 -ra 5 6 7 8 13 14 15 16 -ra -velz
bounda_time 21 0. 0. 1. -1.e-3
control_timestep 10 1. 1.
end_data
```

Three lines of the `.dbs` file show the conversion and its rule:

```
element  1  -hex27 1 9 2 10 21 11 3 12 4 17 22 18 23 24 25 19 26 20 5 13 6 14 27 15 7 16 8
element_intpnt_npoint  1  27
element_intpnt_method  1  -gauss
```

Nodes 21 to 27 are the seven nodes that the conversion added: the centres of the base, y0, x0, x1, y1 and top faces and the body centre. The dofs of a node are the velocities, the displacements and the six stress components, so the third value of a `node_dof` line is `-velz`, the sixth `-disz` and the last `-sigzz`. The prescribed nodes of the top plane move by -0.001 and the vertical mid-edge node 17, which is free, sits at -0.0005:

```
node_dof  5  0 0 -0.001 0 0 -0.001 0 0 7.97972798949e-17 0 2.29850860567e-16 -0.693181818179
node_dof  17  0 0 -0.0005 0 0 -0.0005 0 0 1.2490009027e-16 0 2.81025203108e-16 -0.693181818179
```

## Output

The conversion leaves no `-hex20` element behind: `element` in the `.dbs` file holds the `-hex27` records. The `-hex20` name is only an input convenience; `control_mesh_map` sees the `-hex27` element as well.

## Notes

- `mesh_convert_hex20()` in `mesh.cc` runs at the start of every step, before the extrusion, the mesh map and the interface conversion, and it is idempotent: converted elements are `-hex27` and are skipped on the next step. Running it at every step means that a calculation that evaluates an element outside the time stepping (a post-processing step at its own control index, for instance) never meets a raw `-hex20`.
- An interface between two `-hex20` solids is converted after the solids: the `-quad8` interface face of an interface group becomes a `-hex18` interface and finds the face centre that the solid conversion created on the shared face ([hex18](hex18.md)).
- The conversion of the node numbers into the `-hex27` order, as the example shows:

| `-hex27` slot | Nodes per plane of the tensor grid | Comes from `-hex20` node |
|---|---|---|
| 1 to 9 | Base plane: BL, BM, BR, LM, centre, RM, TL, TM, TR | 1, 9, 2, 10, new, 11, 3, 12, 4 |
| 10 to 18 | Mid plane: vertical at BL, centre of the y0 face, vertical at BR, centre of the x0 face, body centre, centre of the x1 face, vertical at TL, centre of the y1 face, vertical at TR | 17, new, 18, new, new, new, 19, new, 20 |
| 19 to 27 | Top plane: BL, BM, BR, LM, centre, RM, TL, TM, TR | 5, 13, 6, 14, new, 15, 7, 16, 8 |

- A face centre is the average of the four corners of its face and the body centre the average of the eight corners. A new node that coincides with an existing node within 1e-10 is not created: that node is reused, which joins neighbouring elements.
- The new nodes have no node number in the input file, so a boundary condition written with node numbers cannot name them; use a selector that reaches them, such as `-all` in `bounda_dof`. In the example the top face centre node 27 stays free and the face therefore carries a small quadratic bulge, which is why the stress is not exactly -1; the same model written as `-hex27` with all 27 node numbers, or with a boundary that fixes the whole face, gives the uniform value.
- The default integration rule of the converted `-hex27` element is the 3 by 3 by 3 Gauss rule, 27 points (`pol()` in `polynom.cc`): `element_intpnt_npoint` is 27 and `element_intpnt_method` is `-gauss`. `group_integration_points -minimal` gives 2 by 2 by 2 and `group_integration_method -lobatto` puts the 3 by 3 by 3 points at the nodes.
- The nodal recovery of the converted element is the one of a `-hex27`: for each element the 27 point values are fitted by least squares of a linear field in the physical coordinates (`recovery_fit_kind()` and `recovery_fit_factor()` in `miscel.cc`), and a node is the arithmetic mean of the values of the adjacent elements. The nodal values of the state dofs are also written per element in `element_dof`. With the `-lobatto` rule, whose points are the nodes, the nodal value is the point value at the node instead of the fit.
- `point_el()` in `point_el.cc` locates a point of the converted element with the tensor Newton iteration over the three natural coordinates of the 3 by 3 by 3 grid, so [post_point](post_point.md) works on the element.
- The element works in 3D only.

## Differences with the Professional version

- `control_mesh_map` on a `-hex20`: this program converts every `-hex20` to `-hex27` before the first step, so the mapped element is a `-hex27` and becomes a `-hex8` on the way back, while the Professional maps it back to a `-hex20` (row `MESH-MAP-HEX20` in `DIVERGENCES-PROFESSIONAL.md`). The calculation of a `-hex20` mesh itself agrees with the Professional.

## See also

- [hex18](hex18.md)
- [quad8](quad8.md)
- [control_mesh_map](control_mesh_map.md)
- [control_mesh_convert](control_mesh_convert.md)
- [element_dof](element_dof.md)
- [post_point](post_point.md)

## History

The conversion of `-hex20` to `-hex27` was verified against the Professional layout of a shared face centre and its node permutation on 2023-10-25; the deduplication of the face centres by coordinates was added for stacked meshes. `control_mesh_map` of a `-hex20` was recorded as a known difference on 2026-11-11.
