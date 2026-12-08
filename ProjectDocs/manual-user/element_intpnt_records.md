# element_intpnt_h / _iso_coord / _method / _npoint / _coord / _detf / _dof_average

## Description

Print records (manual Professional 6.438, 6.439, 6.442, 6.443) that
show, per element, the space integration rule the calculation actually
uses, and three records the Professional 02-08-2026 also writes for every
element (`_coord`, `_detf`, `_dof_average`):

| record | values | meaning |
|---|---|---|
| `element_intpnt_method index method` | 1 | the integration method: `-gauss`, `-lobatto` or `-reduced` for the bar, quadrilateral and hexahedron elements and the interfaces with a quadrilateral face; `0` (an integer, not a name) for the triangles, tetrahedra and prisms |
| `element_intpnt_npoint index npoint` | 1 | the number of integration points |
| `element_intpnt_iso_coord index ...` | npoint x ndim | per point the isoparametric coordinates |
| `element_intpnt_h index ...` | npoint x nnol | per point the value of the interpolation polynomial of every node of the element |
| `element_intpnt_coord index ...` | npoint x ndim | per point the physical coordinates, sum of h times the node coordinates |
| `element_intpnt_detf index ...` | npoint | per point 1 + div u, plus u_r / r in an axisymmetric group: the linear volume ratio of the displacement (1 without `materi_displacement`); not written for interfaces |
| `element_intpnt_dof_average index ...` | nuknwn | the plain mean over the points of `element_intpnt_dof` (no volume weights); zeros for an element without that record |

They are useful to check which rule an element gets from
`group_integration_method` / `group_integration_points` (and from the
automatic switches, for example the Gauss rule of an axisymmetric Lobatto
element touching the axis), and to interpolate nodal values to the
integration points of a post-processing script.

The records are written in every run, for every element, in the database
(`.dbs`); there is no switch. They are set at the start of every time step
and again before the database is printed, so `_detf` and `_dof_average`
show the printed state. They are
print-only: they are ignored when read from an input file.

## Layout

- Point-major: first all the values of point 1, then point 2, ...
- `element_intpnt_iso_coord`: the bar, quadrilateral and hexahedron points
  are tensor points in [-1,1], xi fastest. Triangles give the area
  coordinates (L1, L2), tetrahedra (L1, L2, L3), prisms (L1, L2, zeta) with
  zeta in [-1,1].
- `element_intpnt_h`: per point the `nnol` nodal values in the node order
  of the element.
- Interface elements (`group_interface -yes`): one point per facing node
  pair (node i of side 1 and node i of side 2); `h` is 1/2 on both nodes of
  the pair. 2D sides: Lobatto points (xi, 0), method `-lobatto`. 3D
  quadrilateral faces (hex8, hex18): the Lobatto points (xi, eta, 0), xi
  fastest, method `-lobatto`. 3D triangular face (prism6): the corners
  (1,0,0), (0,1,0), (0,0,0), method `0`.
- Truss, beam, spring and contact spring elements get no records.

## Example

`element_intpnt_quad4_1.dat` (validation-suite/test-2026), one unit quad4
with the default rule, gives

```
element_intpnt_h  1  0.622008 0.166667 0.166667 0.0446582 0.166667 0.622008 ...
element_intpnt_iso_coord  1  -0.57735 -0.57735 0.57735 -0.57735 -0.57735 0.57735 0.57735 0.57735
element_intpnt_method  1  -gauss
element_intpnt_npoint  1  4
```

Other tests: `element_intpnt_coord_detf1` (plane and axisymmetric
`_coord`, `_detf`, `_dof_average`), `element_intpnt_detf_nodisp1`,
`element_intpnt_duplicate_step1`, `element_intpnt_duplicate_last1`,
`element_intpnt_tria3_1`, `element_intpnt_interface_quad4_1`,
`element_intpnt_1d1`, `element_intpnt_2d1`, `element_intpnt_3d1`,
`element_intpnt_interface2d1`, `element_intpnt_interface3d1`.

## Differences with the Professional version

- Before 2026-11-30 `element_intpnt_h` was not written when npoint x
  nnol exceeds 190 values (hex27 3x3x3, prism15 21 points, quad16 4x4);
  it is now written in full like the Professional (729 values for a
  hex27, equal to 3e-13).
- `control_mesh_duplicate_element_group` and `control_mesh_mirror` of a
  hex27 copy its records; the Professional 02-08-2026 stops with
  "assertion failed" when it duplicates a hex27 group (class D,
  DIVERGENCES HEX27-COPY-ASSERT). Before 2026-11-30 the GNU aborted too.
- The records show the GNU rule, so the known rule divergences appear in
  them: the prism6 interior triangle points (C75, the Professional uses
  the triangle corners) and the default `-reduced` factor 10 (C80, the
  Professional applies 1: points at the nodes).
- Right after `control_mesh_duplicate_element_group` the GNU prints the
  rule of the new group, the rule the copy is integrated with in the next
  step; the Professional 02-08-2026 still prints the copied records of the
  source element until that step (class D, DIVERGENCES
  INTPNT-DUPLICATE-PRINT). Before 2026-12-01 the GNU printed the new rule
  followed by the rest of the copy (a 1.79769e+308 inside
  `element_intpnt_h` and `_iso_coord`).
- Before 2026-12-01 `element_intpnt_coord`, `_detf` and `_dof_average`
  were not written.
- Without unknowns (no `materi_*` / `condif_*` dof) the Professional
  writes no `element_intpnt_*` record; the GNU writes the four rule
  records (as before 2026-12-01) but not `_coord`, `_detf` and
  `_dof_average`.
- `element_intpnt_detf` = the Professional on small-displacement probes
  (plane and axisymmetric quad4, tet4); a `-updated` or large-displacement
  calculation was not measured.
