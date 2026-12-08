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

## Differences with the Professional version

None known: the Professional 02-08-2026 gives the same uniform field
(probes c155, quad4 and quad9). Until 2026-12-08 the GNU lumped the load
at the node radius (`ar w_i 2 pi r_i`): the axis node got no load and the
top displaced -0.00035 / -0.00094 / -0.00120 (BACKLOG C155). The total
load was the same.
