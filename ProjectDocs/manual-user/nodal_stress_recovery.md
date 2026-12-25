# nodal_stress_recovery

The stress reported at a node is the arithmetic mean of the per-element nodal stresses of the elements that share the node.

**Status:** complete

## Description

### The rule

The stress that is reported at a node (`node_dof`, `post_point_dof` and the
stress fields written to `.flavia.res`) is the absolute weighted average of
the per-element nodal stresses of the elements adjacent to the node, with
weight 1 per element:

```
sigma_node = sum_e (element stress of e at the node) / (number of adjacent elements)
```

The per-element nodal stress is in turn a least-squares fit, or a point value,
of the integration-point stresses of the element. The same arithmetic mean
applies to every element type, including the simplex elements and the 1-point
`bar2`, and to the nodal strain tensors (see
[nodal_strain_recovery](nodal_strain_recovery.md)).

The rule is visible where a node is shared by elements with very different
stiffness. Two `tria3` of area 0.5 and 2, with different stiffness, share an
edge: node 2 reports `sigxx` 6.4643, the mean of the two element values
1.0938 and 11.8348. An area-weighted average would report 9.6866 there.

### quad4 and quad9

For the 2D Gauss rules the per-element nodal value is:

- `quad4` with 2 x 2 Gauss points (default) and `quad9` with 2 x 2 points
  (`group_integration_points -minimal`): a least-squares plane
  `a + b x + c y` through the integration-point values, fitted in the PHYSICAL
  coordinates and evaluated at the node. On rectangles and parallelograms
  this equals the bilinear extrapolation; on distorted elements the nodal
  stresses differ from it by up to tens of per cent of the local value.
- `quad4` with 1 point (`-minimal`): the point value of the element, so the
  node is the plain mean of the adjacent element values.
- an axisymmetric `quad4` element with a node exactly on the symmetry axis
  (r = 0): the shape-function weighted average of its point values. An element
  that only comes close to the axis (r = 1e-6) uses the plane fit.

Example: a laminar tube flow on axisymmetric `quad4` reports node 3 `sigxx`
-159.58, equal to the Professional and no longer -66.40. Examples of the
distorted and point-mean cases: the `recovery_quad4_distorted_plane1`,
`recovery_examp1_quad4_point_mean1` and `recovery_incnav4_quad9_minimal1`
inputs of the test suite. The strain tensors and the other recovered
integration-point states follow the same rule.

### The 3D elements and the other Gauss rules

The physical-coordinate fit covers every quad and brick Gauss rule and the
`tet10` and `prism6` rules:

- `quad9` 3 x 3 (default), `hex8` 2 x 2 x 2 (default), `hex27` 3 x 3 x 3
  (default) and 2 x 2 x 2 (`-minimal`), `tet10` (5-point rule) and `prism6`
  (6 points): the least-squares linear field `a + b x + c y (+ d z)` through
  the integration-point values, in PHYSICAL coordinates, evaluated at the node.
  On parallelograms, parallelepipeds and straight-edged `tet10` this equals the
  fit in the natural coordinates; on curved or distorted elements it differs
  by typically 2 to 15 per cent of the local stress. The `prism6` used an area
  weighted average before.
- `hex8` with 1 point (`-minimal`): the point value, as for the `quad4`.
- an axisymmetric `quad9` (3 x 3 and 2 x 2) with a node exactly on the axis:
  the shape-function weighted average, as for the `quad4`.

Examples with Professional targets: `recovery_hex8_distorted1`,
`recovery_hex8_point_mean1`, `recovery_hex27_distorted1`,
`recovery_tet10_curved1`, `recovery_prism6_linear1`,
`recovery_quad9_curved1`, `recovery_quad9_axis1`.

### Bars and quad16

The 1D continuum bars (`bar2`, `bar3`, `bar4` with
`number_of_space_dimensions 1`) and the `quad16` follow the same rules,
measured on the Professional:

| rule | per-element nodal value |
|---|---|
| Gauss, any number of points (`bar2` `-maximal`, `bar3`, `bar4`, `quad16` default and `-minimal`) | least-squares line `a + b x` (for the `quad16`: plane `a + b x + c y`) in physical coordinates, evaluated at the node |
| `-reduced` (Lobatto points, the factor is not applied) and Lobatto `-minimal` | the same physical linear fit |
| Lobatto `-maximal` (the points are the nodes) | the point value |
| 1 point (`bar2` default) | the point value |

The node is the arithmetic mean over the adjacent elements, and an axisymmetric
`quad16` with a node on the axis uses the on-axis rule of the `quad4` and
`quad9`. Truss and beam elements carry no recovered nodal stress; their results
are `element_truss_force` and `element_beam_force_moment`. The `hex64` element
is accepted by neither version.

Examples with Professional targets: `recovery_bar2_gauss2_mean1`,
`recovery_bar3_gauss_fit1`, `recovery_bar3_lobatto_minimal1`,
`recovery_bar3_reduced1`, `recovery_bar4_gauss_fit1`,
`recovery_bar4_lobatto1`, `recovery_quad16_gauss_fit1`,
`recovery_quad16_lobatto1`, `recovery_quad16_lobatto_minimal1`,
`recovery_quad16_axisym_lobatto1`.

Minimal input (a `bar3` with the Lobatto `-minimal` rule, every node
prescribed):

```
number_of_space_dimensions 1
materi_velocity
materi_stress
end_initia
node 1 0.25
...
element 1 -bar3 1 2 3
...
group_type 0 -materi
group_materi_viscosity 0 1.0
group_integration_method 0 -lobatto
group_integration_points 0 -minimal
```

### tet4 `-maximal`, prism15 and prism6 `-minimal`

With these three rules every element and integration rule is covered:

| element and rule | integration points | per-element nodal value |
|---|---|---|
| `tet4` `-maximal` | 5 (Keast: centroid and 4 interior points) | least-squares plane in physical coordinates (the tet4 stress is constant, so the point value) |
| `prism15` (every value) | 21 (7 triangle points x 3 z levels) | least-squares plane `a + b x + c y + d z` in physical coordinates |
| `prism6` `-minimal` | 2 (triangle centroid at the two Gauss levels, weight 1/4 each) | `sum_g h_n(g) sigma_g / sum_g h_n(g)`, a weighted mean of the two point values |

The node is the arithmetic mean over the adjacent elements, as everywhere else.
The `tet4` `-maximal` rule is the 5-point Keast rule of the manual; the
`prism15` rule is the standard degree-5 Dunavant rule with the corrected
triangle points; the `prism6` `-minimal` rule is an under-integrated rule (one
spurious mode per element, restrained by the mesh in every case tried) that
passes the patch test. For a cantilever 10 x 1 x 1 under an end load
(Timoshenko), the tip error of the `prism6` is -18.0, -7.1 and -2.8 per cent
on the meshes 10 x 1 x 1, 20 x 2 x 2 and 40 x 2 x 4, against -34.7, -13.1 and
-4.85 per cent for the default 6-point rule. The default, `-normal` and
`-maximal` keep the 6-point rule.

Examples with Professional targets: `recovery_tet4_maximal1`,
`recovery_prism15_fit1`, `recovery_prism6_minimal1`,
`prism6_minimal_cantilever1`, `prism15_elastic_shear1`.

Minimal input (a `prism6` with the 2-point rule):

```
number_of_space_dimensions 3
materi_velocity
materi_displacement
materi_stress
end_initia
...
element 1 -prism6 1 2 3 4 5 6
...
group_type 0 -materi
group_materi_elasti_young 0 1.0
group_materi_elasti_poisson 0 0.3
group_integration_points 0 -minimal
```

### Convected stress on a fixed mesh

On a mesh fixed in space with `convection_apply -yes`, the nodal stress is the
same absolute recovery of the integration-point stress; neither program
convects the integration-point stress itself. Example: a `sigzz` pulse with a
uniform velocity of 1 stays at 0.5, 1.0 and 0.5 at the nodes
(`convected_stress_recovery1`). Use a Lagrangian mesh
(`options_mesh -follow_material`) when the stress history of a solid matters,
or carry the integration-point state with `convection_intpnt_apply -yes` (see
[convection_intpnt_apply](convection_intpnt_apply.md)).

### Deleted and reactivated elements

A currently deleted element is excluded from the recovery: it contributes
neither to the numerator nor to the denominator. A node whose only adjacent
element is deleted keeps its previous stress, and a node shared with a live
element is recovered from the live elements alone. Two `bar2` in series with
the right one deleted by 40 per cent and then reactivated
(`control_mesh_delete_geometry_factor` with `control_mesh_delete_geometry_stop`
and `control_reset_dof -sigxx 1`) report the shared node 2 with `sigxx` 0.8, as
the Professional; the node exclusive to the deleted element keeps 1.0.

### Absolute recovery in every case

The absolute weighted average is applied in every case: the nodal stress is
always the recovery of the integration-point stress, also in a model with an
independent strain unknown (`materi_strain_total` and the plastic and elastic
strain variants). The former incremental update differs from the Professional
when the old nodal stress is not the average of the old point stresses, for
example with an initial stress given by `node_dof` only (`mohrcou2`: the
Professional prints nodal `sigxx` 0) or at a node shared by elements whose
stresses differ (`materi_direct_wall`). A `bar2` with `materi_strain_total`, a
nodal `sigxx` of -10 from `node_dof` and no strain now reports `sigxx` 0 at both
nodes.

## Syntax

No keyword. The recovery applies whenever the nodal stress is a recovered field
(`materi_stress`, see the initialization part of a model) and depends on the
integration rule of the element group:

```
group_integration_method <index> -gauss|-lobatto|-reduced
group_integration_points <index> -minimal|-normal|-maximal
```

## Parameters

| Parameter | Meaning |
|---|---|
| `group_integration_method` | Rule of the element group. The per-element nodal value follows the rule actually used, including the `-reduced` and Lobatto forms; see [integration_quadrature_and_stress_recovery](integration_quadrature_and_stress_recovery.md). |
| `group_integration_points` | Number of points of the rule. `-minimal` selects the 1-point rules that take the point value and the corner fit of the Lobatto `quad9` and `hex27` rules. |

## Example

Two `tria3` of different area and stiffness share the edge 2-3. Node 2 takes
the arithmetic mean of the two element stresses:

```tochnog
echo -no
number_of_space_dimensions 2
materi_velocity
materi_displacement
materi_strain_total
materi_stress
end_initia
node 1 0 0
node 2 1 0
node 3 0 1
node 4 3 2
element 1 -tria3 1 2 3
element 2 -tria3 2 4 3
element_group 1 0
element_group 2 1
group_type 0 -materi
group_materi_elasti_young 0 1.e4
group_materi_elasti_poisson 0 0.2
group_type 1 -materi
group_materi_elasti_young 1 3.e4
group_materi_elasti_poisson 1 0.3
bounda_dof 0 1 -velx -vely
bounda_time 0 0. 0. 1.e10 0.
bounda_dof 1 3 -velx
bounda_time 1 0. 0. 1.e10 0.
bounda_dof 2 2 -vely
bounda_time 2 0. 0. 1.e10 0.
bounda_dof 3 4 -velx
bounda_time 3 0. 1.e-3 1.e10 1.e-3
bounda_dof 4 4 -vely
bounda_time 4 0. 5.e-4 1.e10 5.e-4
control_timestep 10 1. 1.
target_item 0 -node_dof 2 -sigxx
target_value 0 6.464302186941 6.5e-06
end_data
```

The reported `sigxx` of node 2 is 6.4643, the mean of the two element values
1.0938 and 11.8348. The strain tensors of node 2 follow the same rule.

## Output

The recovered nodal stress appears in `node_dof` (the six stress labels
`-sigxx` ... `-sigzz`), in `post_point_dof` at a post point, and in the nodal
stress fields of `.flavia.res`. `post_point_dof` interpolates the averaged
nodal field, so it agrees with `node_dof` (see the difference `PPD` below).

## Notes

- The `tria6` integrates with 7 points (default and `-maximal`) or 4 points
  (`-minimal`) and its nodal stresses are recovered with the physical linear
  fit `1,x,y` per element and the arithmetic mean, plane and axisymmetric. An
  element with a node on the axis keeps the fit, unlike the quads. Tests:
  `recovery_tria6_curved1`, `recovery_tria6_minimal1`,
  `recovery_tria6_axisym1`.
- The axisymmetric `tria3` `-maximal` rule uses 3 points at the nodes,
  recovered as the plane `tria3` (point value at the node, arithmetic mean);
  an element with a node on the axis uses the 1-point centroid rule, because
  the hoop term of a point on the axis is infinite. The default and `-minimal`
  are 1 point in both versions.
- The strain tensors follow the same recovery operator, see
  [nodal_strain_recovery](nodal_strain_recovery.md).
- The stress of a step is re-evaluated on the solved velocity, see
  [nodal_stress_post_solve_sync](nodal_stress_post_solve_sync.md).

## Differences with the Professional version

Each item is a row of
[DIVERGENCES-PROFESSIONAL.md](../DIVERGENCES-PROFESSIONAL.md).

- **Integration points of the `prism6`** (`C75`, deliberate divergence). The
  GNU samples 3 interior triangle points times 2 Gauss levels and the
  Professional the 3 triangle corners times 2 z levels, so `prism6` nodal
  stresses agree only where the stress field is linear in the element.
- **`prism15` with `group_integration_points -minimal`** (`C82`, deliberate
  divergence). The GNU keeps the 21-point rule because the 8-point rule of the
  Professional has a negative centroid weight and an indefinite element
  stiffness; its nodal stresses differ by 0.9 per cent of the scale. See
  [prism15](prism15.md).
- **Point counts of `tria3` and `tet10` under `-maximal`** (`C83`, deliberate
  divergence from the manual). The manual names 4 and 10 points without giving
  them; the GNU and the Professional both use the 3 nodes and the 5 Keast
  points, so the results agree. The classic 4-point triangle rule has a
  negative centroid weight, as the `prism15` case above.
- **Convected stress path** (`C72`). The nodal stress is the absolute recovery
  of the frozen integration-point stress, as in the Professional. On the
  Eulerian channel-flow input (`convection_apply -yes`, `inertia_apply -no`,
  `group_materi_stokes -no`) the Professional velocity drifts in time although
  the problem is steady, while the GNU stays steady (`C72-V1`, Professional
  suspected). The other residuals of the convected path (the Stokes gap with
  and without `convection_apply`, the `cd_method` rigid rotation whose shear
  stress drops to 0) are Professional suspected too and the GNU keeps its
  behaviour.
- **`post_point_dof` of a recovered stress or strain** (`PPD`). The GNU
  interpolates the averaged nodal field; the Professional uses an
  element-local recovered value. A target on a recovered `post_point_dof`
  inherits the difference; see
  [integration_quadrature_and_stress_recovery](integration_quadrature_and_stress_recovery.md).

## See also

- [integration_quadrature_and_stress_recovery](integration_quadrature_and_stress_recovery.md)
- [nodal_strain_recovery](nodal_strain_recovery.md)
- [nodal_stress_post_solve_sync](nodal_stress_post_solve_sync.md)
- [convection_apply](convection_apply.md)
- [convection_intpnt_apply](convection_intpnt_apply.md)
- [prism15](prism15.md)

## History

- Absolute weighted average replaces the accumulated increments: 2026-09-15.
- Arithmetic mean also for `tria3` (default and `-maximal`), `tria6`, `tet4`
  (1 point) and the 1-point `bar2`, instead of area/volume weighting: F4 T6f
  WU1, 2026-10-11 (`tria3_nodal_recovery_mean1` node 2 sigxx 6.4643 against
  9.6866 before).
- `quad4` and 2 x 2 `quad9` plane fit in physical coordinates: F4 T6f K21,
  2026-10-12 (`recovery_tube1_axis1` node 3 sigxx -159.58 against -66.40).
  3 x 3 `quad9`, `hex8`, `hex27`, `tet10`, `prism6` and the on-axis `quad9`:
  F4 T6f C70, 2026-10-13.
- Convected stress absolute recovery: F4 T6f C72, 2026-10-13 (`c1a1ae9`);
  before, the nodal stress was transported at about v times the integration
  point volume.
- Bars and `quad16`: F4 T6f C67, 2026-10-16. `tet4` `-maximal`, `prism15` and
  `prism6` `-minimal`: C67 remainder and C76, 2026-10-16 (`prism15`
  displacements had been up to 3.7 per cent off; `prism6` `-minimal` had been
  ignored). `tria6` 7 and 4 points: C66, 2026-10-16. Axisymmetric `tria3`
  `-maximal`: C83, 2026-10-16.
- `prism6` interior integration points kept: C75, project owner 2026-10-13.
  `prism15` `-minimal` keeping 21 points: C82, project owner 2026-10-16.
  `tria3` and `tet10` `-maximal` point counts: C83, owner 2026-10-16.
- `post_point_dof` of recovered fields keeps the averaged nodal field: PPD,
  owner 2026-11-25. Convected-path residuals class D: C72, owner 2026-11-25;
  `C72-V1` owner 2026-10-18.
- Absolute recovery also with `materi_strain_total`: STRESS-RECOVERY-INCREMENTAL
  closed, 2026-12-06. Birth and death take the absolute form:
  STRESS-RECOVERY-BIRTH closed, 2026-12-06.
- One-iteration reporting lag of `mpc5` closed by the post-solve stress sync:
  2026-09-15.
