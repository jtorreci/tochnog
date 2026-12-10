# interface_prism12

The 12-node interface element: a `-prism12` element in a `group_interface
-yes` group (manual 6.624, "available for -quad4, -quad6, -hex8, -hex18,
-prism6 and -prism12"). It connects two quadratic triangular faces (two
`-tria6` sides), for example the top face of one `-prism15` or `-prism18`
and the bottom face of the next. Available since 2026-12-06
(PRISM12-INTERFACE).

## Why it is useful

A linear `-prism6` interface between quadratic solid elements leaves the
mid-edge nodes unconnected. The `-prism12` interface uses all six nodes of
each quadratic face, so a quadratic jump field is carried exactly.

## Input

```
element  index  -prism12  n1 ... n6  n7 ... n12
element_group  index  igroup
group_interface  igroup  -yes
group_interface_materi_elasti_stiffness  igroup  kn  kt  kt2
```

- `n1 ... n6`: side 1, in the `-tria6` order of the `-prism12` base:
  corner, mid-edge, corner, mid-edge, mid-edge, corner (the same order as
  [prism12](prism12.md)).
- `n7 ... n12`: side 2, the facing nodes in the same order (node 7 faces
  node 1, and so on).
- The normal is the normal of side 1 (right-hand rule over its corners 1,
  3, 6); the first tangent points from corner 6 to corner 1, as for the
  `-prism6` interface.

All the mechanical interface options of [group_interface](group_interface.md)
apply (stiffness, friction, cohesion, gap, memory, resets, the
`element_interface_*` output records).

## Integration and output

- 7 integration points: the 7-point tria6 rule on the side. The jump is
  interpolated with the tria6 shape functions, so a jump that is quadratic
  over the face is exact at every point.
- `element_intpnt_npoint` is 7, `element_intpnt_method` 0;
  `element_intpnt_h` is half the tria6 shape function on both sides (the
  mean of the two sides).
- `element_interface_intpnt_stress` / `_strain` / `_direction` hold 7
  points.
- `element_dof` (the nodal values of `options_element_dof`): the
  least-squares tria6 field through the 7 point values, the same value on
  both nodes of a pair. Exact for a quadratic field.

## Example

`validation-suite/test-2026/interface_prism12_2.dat`: two `-prism15`
blocks with a `-prism12` interface (element 3) between them:

```
element 3 -prism12 4 13 5 15 14 6 16 25 17 27 26 18
element_group 3 1
group_type 1 -materi
group_interface 1 -yes
group_interface_materi_elasti_stiffness 1 100. 50. 70.
group_interface_materi_memory 1 -total_linear
```

## Differences with the Professional version

- `element_dof`: the Professional 02-08-2026 prints nodal values that do
  not reproduce the field (for the quadratic jump of
  `interface_prism12_1`: -8.74 / 2.49 / 8.79 / 2.72 / 3.71 / 14.48 where
  the field is 1 / 2 / 5 / 2.375 / 4.625 / 6.5). The GNU prints the
  field. DIVERGENCES PRISM12-INTERFACE-NODAL, class D. The point values
  (strain, stress, averages, nodal forces, direction) are equal.

## Limitations

- Ground flow and heat (since 2026-12-09, C133):
  `group_interface_groundflow_permeability`,
  `group_interface_groundflow_capacity` and
  `group_interface_condif_conductivity` couple the two tria6 sides
  consistently through the 7 points (flux = integral of N_a times the
  pressure / temperature jump). Permeability and conductivity equal to
  the Professional 02-08-2026; the Professional ignores the capacity on
  a prism12 interface (class D PRISM12-INTERFACE-CAPACITY), the GNU
  applies it.
- `control_mesh_convert` (6.158) creates interface `-prism12` elements
  from `-tria6` / `-prism15` since 2026-12-09;
  `control_mesh_generate_interface` generates them between two `-tet10`
  on shared nodes since 2026-12-10, as the Professional.
