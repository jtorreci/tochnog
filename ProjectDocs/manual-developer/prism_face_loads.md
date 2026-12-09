# prism_face_loads (developer)

BACKLOG C133 (part), 2026-12-09.

## Where

`area.cc`:

- Side tables `border_nodes_prism18_tria/_quad`,
  `border_nodes_prism15_tria/_quad`, `border_nodes_prism12_tria/_quad`.
  End faces in the tria6 node order (corner 1, mid 1-2, corner 2,
  mid 3-1, mid 2-3, corner 3); lateral faces as a lattice along one
  tria6 edge (i fastest) times the zeta layers; the prism15 lateral face
  is the 3x3 lattice without its centre. Element node orders:
  `polynom.cc` `prism18_shape` / `prism12_shape`, `miscel.cc` prism15.
- `area()`: the end faces in pass 0, the lateral faces in pass 1 (the
  `quad6_second_pass` label, as the prism6). The interface `-prism12`
  (GROUP_INTERFACE) keeps no side table.
- `prism_face_kind(sides)`: FACE_TRIA6 / FACE_QUAD9 / FACE_QUAD6 /
  FACE_QUAD8 from the side table pointer (prism12 end and lateral faces
  both have 6 nodes).
- `prism_face_shape()`: face shape functions and derivatives; the tria6
  face reuses `prism18_shape(L1, L2, -1)`.
- `prism_face_integrals()`: w[k] = integral N_k |J|, and the integral of
  N_k n |J| (same outputs as `quadratic_side_integrals()`); 7-point
  Dunavant rule on the tria6 face (weights 9/80, (155 +- sqrt15)/2400),
  4x4 Gauss on the lateral faces. The face normal is oriented by the
  vector from the element centre to the side centre: the chord normal of
  the first three side nodes is degenerate on these faces (a corner and
  its mid node are collinear).

## Verification

Least-squares fit of the nodal loads from unit `bounda_force` responses
(Professional and GNU compliance columns): GNU = the consistent loads to
1e-15; Professional = consistent on the prism18 faces and the tria6 end
faces, asymmetric on the prism15 / prism12 lateral faces (class D
C133-PRISM-LATERAL-FACE). Tests `force_edge_prism18_side1`,
`force_edge_normal_prism18_top1` (Professional targets),
`force_edge_prism15_side1`, `force_edge_prism12_side1` (GNU targets).

## Pending

`element_normal_sides()` and `mesh_boundary_sides()` do not list the
quadratic prisms yet (element_normal, node_boundary), nor do refine /
split / mpc polishing / geometry_moving sampling (BACKLOG C133).
