# axisymmetric_edge_load

## Description

In an axisymmetric model (`group_axisymmetric -yes`, 2D, x = radius) an
edge load (`force_edge`, `force_element_edge_normal`, edge convection /
radiation / flux, water edge pressure) acts on a ring. Its nodal value is
the consistent integral of the shape function over that ring:

    F_i = integral( N_i q 2 pi r ds )

So a uniform pressure on the top of a cylinder gives a uniform axial
displacement, also at the axis node.

## Usage

No extra record: it applies to every edge load of an element group with
`group_axisymmetric -yes`.

## Example

`validation-suite/test-2026/axisym_edge_load_consistent1.dat`: cylinder
r 0..1, z 0..1 (2x2 quad4, E 1000, nu 0), pressure 1 on the top edge:
disy = -0.001 at every top node (also with one `-quad9`).

## Triangles

`-tria3` (and `-tria6`) sides keep the load at the node radius
(`ar w_i 2 pi r_i`), as the Professional 02-08-2026: on the same cylinder
with 8 tria3 the top displaces -5.5295e-04 / -9.7288e-04 / -1.1220e-03
(test `axisym_edge_load_tria3_1`, equal to 1e-12). For tria6 both rules
give the same loads. This is less accurate than the consistent integral
(a mesh of quadrilaterals is preferable for axisymmetric edge loads).

## Differences with the Professional version

None known: the Professional 02-08-2026 gives the same uniform field on
quad4 / quad9 sides and the lumped load on tria3 sides (probes c155 and
the independent verification of 2026-12-08, also for edge convection and
heat flux). Until 2026-12-08 the GNU lumped the load
at the node radius (`ar w_i 2 pi r_i`): the axis node got no load and the
top displaced -0.00035 / -0.00094 / -0.00120 (BACKLOG C155). The total
load was the same.
