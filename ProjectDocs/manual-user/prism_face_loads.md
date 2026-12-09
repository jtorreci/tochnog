# prism_face_loads

## Description

The edge load families (`force_edge`, `force_edge_normal`,
`force_edge_water`, the convection / radiation and flux edge families,
`support_edge_normal`) load the faces of the quadratic prisms
[prism15](prism15.md), [prism18](prism18.md) and [prism12](prism12.md)
(BACKLOG C133, 2026-12-09). Before, these elements stopped with
`Error: prism18 not available for force_element_edge.`

Each face is integrated consistently on its curved geometry: the nodal
load of side node k is the integral of N_k times the load over the face,
so the resultant equals the load times the face area and a uniform
pressure gives a uniform stress state.

| Element | End faces (2) | Lateral faces (3) |
|---------|---------------|-------------------|
| prism18 | 6-node tria6 | 9-node 3x3 face |
| prism15 | 6-node tria6 | 8-node serendipity face |
| prism12 | 6-node tria6 | 6-node 3x2 face (quadratic x linear) |

On a flat face of area A the nodal shares are: tria6 corners 0 and mid
nodes A/3; serendipity corners -A/12 and mid nodes A/3; 3x2 face
A/12, A/3, A/12 on each row of three.

## Input

No new records: use the edge load records as for any other element, e.g.

```
geometry_quadrilateral 2 -1. 0. -1. 2. 0. -1. -1. 0. 2. 2. 0. 2. 1.e-4
force_edge 1 0. 1. 0.
force_edge_geometry 1 -geometry_quadrilateral 2
```

A face is loaded when all its nodes lie in the selecting geometry.

## Example

`validation-suite/test-2026/force_edge_prism18_side1.dat`: one unit
`-prism18`, bottom fixed, `force_edge 0 1 0` on the lateral face y = 0.

## Differences with the Professional version

- prism18 (both face kinds) and the prism15 / prism12 end faces: equal
  to the Professional 02-08-2026 (to 1e-11).
- prism15 and prism12 lateral faces: the Professional loads a symmetric
  face asymmetrically (prism15: 1/3 and 13/36 on the two top corners;
  prism12: 7/30, 7/30, -1/15, a total of 0.4 instead of 0.5 on the top
  row). The GNU keeps the consistent loads (DIVERGENCES class D
  C133-PRISM-LATERAL-FACE).
- The Professional runs a continuum prism12 only with
  `group_integration_points -minimal` (DIVERGENCES PRISM12-DEFAULT).
