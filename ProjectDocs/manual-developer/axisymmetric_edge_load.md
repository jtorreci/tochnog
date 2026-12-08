# axisymmetric_edge_load

## Implementation (C155, 2026-12-08)

- `area.cc`, `area()`: the axisymmetric factor of a side node is
  `ar * weight[i] * 2 pi r_eff` with
  `r_eff = axisym_side_radius( nnol_side, side nodes, new_coord, i )`
  (2D only; 1D bar2 end rings and 3D keep the node radius).
- `axisym_side_radius()` (static, area.cc): `integral( N_a r ds ) /
  integral( N_a ds )` over the side with 4-point Gauss, 1D Lagrange
  functions of `nnol_side` equally spaced nodes (side node order along the
  edge, the `border_nodes_*` tables), `r = sum N_k x_k`, `ds = |dx/dxi|`.
  Linear side: `(2 r_a + r_b) / 3`. Quadratic sides use the consistent
  `quadratic_side_integrals()` weights, so their product is the consistent
  integral too. Falls back to the node radius when the denominator
  vanishes.
- Hardcoded: the 4 Gauss points (exact for linear / quadratic sides).

## Verification

Professional 02-08-2026 probes (scratch c155): 2x2 quad4 and one quad9,
top pressure: uniform -1.000e-03, GNU now equal to 1e-12. Test
`axisym_edge_load_consistent1`. `mesh_rotate_force_prism1` (2D phase then
the 3D sweep, no Professional oracle: the Professional rejects its
`bounda_time` layout) got new 3D targets -0.00206131992 / -0.00185202712
(before -0.00205755336 / -0.00185477220).

## Pending

- Quad16 sides keep their Lobatto plane weights (not `integral N_i ds`),
  so the product is close to but not exactly the consistent integral.
- `slide_plasti_friction` (its own ring factor, node radius) is not
  changed.
