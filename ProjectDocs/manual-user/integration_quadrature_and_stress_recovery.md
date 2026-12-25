# Integration quadrature and nodal stress recovery

The default integration rules of the continuum elements and the recovery of the nodal stresses from the integration-point stresses.

**Status:** complete

## Description

### Default integration rules

For the tensor-product elements the default rule is Gauss integration with
one point per node direction:

| element | default rule |
|---|---|
| `bar2` | 1 point |
| `bar3`, `bar4` | 3 points, 4 points |
| `quad4`, `hex8` | 2 x 2, 2 x 2 x 2 Gauss |
| `quad9`, `hex27` | 3 x 3, 3 x 3 x 3 Gauss |
| `quad16` | 4 x 4 Gauss |
| `tria3` | 1 point at the centroid; `-maximal` 3 points at the nodes |
| `tria6` | 7 points (degree 5); `-minimal` 4 points (degree 3) |
| `tet4` | 1 point; `-maximal` the 5-point Keast rule |
| `tet10` | 5 points (Keast, degree 3) for every `group_integration_points` value |
| `prism6` | 6 interior points; `-minimal` 2 points |
| `prism15` | 21 points (7 triangle points x 3 z levels) for every value |

The `hex64` element is accepted by neither version.

The axisymmetric element groups (`group_axisymmetric -yes`) use the same
defaults: a `quad4` is integrated with 2 x 2 Gauss and a `quad9` with 3 x 3
Gauss, as in the Professional. The hoop term is therefore not constant over
the element and the hourglass modes of the `quad4` are restrained.

### Rules selected by the input

`group_integration_method` and `group_integration_points` override the
default per element group. The method is `-gauss`, `-lobatto` or `-reduced`;
`-reduced` is described, with its factor record and the hourglass warning, in
[group_integration_method_reduced](group_integration_method_reduced.md). The
method applies to the tensor elements (bars, quads, hexes); the triangles,
tetrahedra and prisms use their fixed rules.

With `group_integration_method -lobatto` in an axisymmetric group, an element
with a node on the symmetry axis (radius below 1e-9) is integrated with the
Gauss rule instead: the Lobatto points at r = 0 have zero volume and an
infinite hoop strain term u/r. The other elements of the group keep the
Lobatto rule. The same switch applies to `-reduced`, for any factor, also
when the reduced points are off the axis. One element on the axis:

```
group_type 0 -materi
group_axisymmetric 0 -yes
group_integration_method 0 -lobatto
node 1 0. 0.
node 2 1. 0.
node 3 0. 1.
node 4 1. 1.
element 1 -quad4 1 2 3 4
```

The `tria6` integrates with the 7-point rule by default and with `-maximal`,
and with a 4-point degree-3 rule (centroid weight -27/48) under `-minimal`.
All its points are interior, so an axisymmetric `tria6` with a node on the
axis keeps its rule. The `-minimal` rule has a negative centroid weight and
the element stiffness is then indefinite (one negative eigenvalue) on curved
or axisymmetric elements once Poisson's ratio exceeds about 0.4 (0.43 to 0.49
for a curved plane element, 0.39 for an axisymmetric element on the axis).
Straight plane elements are exact and equal to the 7-point stiffness, and the
default 7-point rule is positive semi-definite in every case. Do not use
`-minimal` for a `tria6` with curved or axisymmetric elements and nu > 0.4.

The `prism15` keeps its 21 points under `-minimal`; the 8-point rule of the
Professional is refused because its negative weight makes the element
stiffness indefinite (see [prism15](prism15.md)). The `prism6` honours
`-minimal` with the 2-point rule (the triangle centroid at the two Gauss
levels, weight 1/4 each); it is under-integrated (one spurious mode per
element, restrained by the mesh in every case tried), passes the patch test
and halves the bending error of the 6-point rule. The `tria3` `-maximal` rule
uses the 3 nodes; its axisymmetric form uses 1 point at the centroid when an
element has a node on the axis, because the hoop term of a point at r = 0 is
infinite. Default and `-minimal` are 1 point for `tria3`.

The `number_of_integration_points` record in the initialization part sizes the
per-element integration-point storage of `element_dof` and `element_intpnt_dof`.
Its default is 27, which covers every built-in rule. A rule that needs more
points stops the run with a message that asks for a larger
`number_of_integration_points` (the check is active when `element_dof` is
stored, which is the default).

### Mass matrix and lumping

The mass matrix is row-sum lumped; the lumped masses are the row sums of the
element mass and do not depend on the quadrature. Interface elements keep
their nodal (Lobatto) integration. The exceptions are the `tet10` and the
`tria6`, whose row sums give negative corner masses (tet10) or zero and
negative corner masses (tria6); the GNU lumps them with the positive HRZ
masses, the diagonal of the consistent mass scaled to the element total:
`tet10` corner V/36 and mid-edge 4V/27; `tria6` plane corner A/19 and
mid-side 16A/57, axisymmetric the r-weighted diagonal scaled to 2 pi A r_c.

The groundflow velocity and the condif absorption of a `tria6` use the same
HRZ weight: a uniform pressure gradient gives the velocity k dp/dx at every
node, corners included, and a uniform temperature decays at the same rate at
every node.

### Nodal stress recovery

The stresses are stored at the nodes as the arithmetic mean over the elements
that share the node of a per-element nodal value. The per-element value is a
least-squares fit of the integration-point stresses evaluated at the node;
[nodal_stress_recovery](nodal_stress_recovery.md) gives the rule element by
element. In summary:

- the Gauss rules of the bars, quads and hexes, the `-reduced` rules, `tria3`,
  `tria6`, `tet4` `-maximal`, `tet10`, `prism6` with 6 points and `prism15`
  fit the linear field `1,x,y` (2D) or `1,x,y,z` (3D) in the PHYSICAL
  coordinates and evaluate it at the node. For `-reduced` this holds also
  when its points sit at the nodes;
- a 1-point rule takes the point value (`bar2` default, `quad4`, `hex8`
  under `-minimal`); the `quad9` under `-minimal` has 2 x 2 points and
  takes the linear fit;
- Lobatto `-maximal`, whose points are the nodes (`bar3`, `bar4`, `quad4`,
  `quad9`, `quad16`, `hex8`, `hex27`), contributes the value of the point at
  the node;
- `prism6` `-minimal` uses the weighted mean `sum_g h_n(g) sigma_g /
  sum_g h_n(g)` of its two point values;
- an axisymmetric `quad4` or `quad9` with a node exactly on the axis uses the
  shape-function weighted average of its point values; an element that only
  comes close to the axis (r = 1e-6) uses the linear fit.

With `group_integration_method -lobatto` the same arithmetic mean over the
elements applies. When the Lobatto points sit at the nodes (`quad4`, `quad9`,
`hex8`, `hex27` with the default `-maximal` points) each element contributes
the value of its point at the node. With `group_integration_points -minimal`
the `quad9` and `hex27` points are the element corners and each element
contributes the physical linear fit of those corner values, as for its 2 x 2
Gauss rule. The elements are not weighted by their volume: a node shared by a
small and a large element counts both with weight 1. Minimal example (two
elements of different size sharing the nodes 2 and 5):

```
group_type 0 -materi
group_integration_method 0 -lobatto
node 1 0. 0.
node 2 1. 0.
node 3 3. 0.
node 4 0. 1.
node 5 1. 1.
node 6 3. 1.
element 1 -quad4 1 2 4 5
element 2 -quad4 2 3 5 6
```

The `post_calcul -materi_stress -force` section forces of an axisymmetric
`-lobatto` element that touches the axis use its Gauss rule too, that is the
rule it was integrated with; with the Lobatto rule the moment would be wrong.

The recovery operator depends on the element geometry, so it is built per
element and cached while that element is visited. The 3D elements cache it
too.

A stored static or dynamic reference value produced under an older Lobatto
default can change when the quadrature changes. Re-run the model and
recalibrate the target if the new value matches the Professional.

## Syntax

```
group_integration_method               <index> -gauss|-lobatto|-reduced
group_integration_points               <index> -minimal|-normal|-maximal
group_integration_method_reduced_factor <index> <factor>
group_axisymmetric                     <index> -yes|-no
number_of_integration_points           <n>
```

`number_of_integration_points` belongs to the initialization part, before
`end_initia`; the other four records belong to the data part and take the
element group as their index. `group_integration_method_reduced_factor` is
described on the [group_integration_method_reduced](group_integration_method_reduced.md)
page.

## Parameters

| Parameter | Meaning |
|---|---|
| `group_integration_method` | Integration rule of an element group: `-gauss` (default), `-lobatto` (nodal points) or `-reduced` (points between the nodes and the centre, weighted by the reduced factor). Read for the bars, quads and hexes only. |
| `group_integration_points` | Number of points of the rule: `-minimal` (fewest), `-normal`, or `-maximal` (most). The default is `-maximal`, except for `bar2`, `tria3` and `tet4`, whose default is `-minimal`. `-normal` equals `-maximal` for the tensor elements, `tria6` and `prism6`, and `-minimal` for `tria3` and `tet4`. |
| `group_integration_method_reduced_factor` | Positive factor f of the `-reduced` rule; `f` = 1 puts the points at the nodes, a large `f` approaches the 1-point rule. Default 10. A value of 0 or less is an input error. |
| `group_axisymmetric` | `-yes` selects axisymmetric (r, z) analysis of a 2D mesh; `-no` (default) is plane analysis. |
| `number_of_integration_points` | Initialization-part record: number of integration-point slots stored per element in `element_dof` and `element_intpnt_dof`. Default 27. A rule that needs more points stops the run. |

## Example

A single `quad4` element, stretched by 1e-3 along x over one second and free
to contract in y. Its default rule is 2 x 2 Gauss:

```tochnog
echo -no
number_of_space_dimensions 2
materi_velocity
materi_displacement
materi_strain_total
materi_stress
end_initia
node 1 0 0
node 2 2 0
node 3 0 1
node 4 2 1
element 1 -quad4 1 2 3 4
group_type 0 -materi
group_materi_elasti_young 0 1.
group_materi_elasti_poisson 0 0.3
group_materi_memory 0 -total_linear
bounda_dof 0 -ra 1 3 -ra -velx
bounda_time 0 0. 0. 1. 0.
bounda_dof 1 -ra 2 4 -ra -velx
bounda_time 1 0. 0. 1. 1.e-3
bounda_dof 2 1 -vely
bounda_time 2 0. 0. 1. 0.
control_timestep 0 1. 1.
target_item 0 -node_dof 1 -sigxx
target_value 0 5.4945e-04 1.e-6
end_data
```

The element is 2 units long, so the prescribed velocity of 1e-3 gives the
strain 5e-4. The stress `sigxx` of the nodes is 5.4945e-4
(`E/(1-nu^2)` times the strain, because the element is in plane strain with a
free lateral contraction).

## Notes

- The `-reduced` method with `group_integration_method_reduced_factor`
  replaces the older SRI switch for the new models;
  `group_element_selective_reduced_integration` is unchanged and keeps its
  own effect on the full rule of a `quad4` or `hex8`.
- A `prism12` or `prism18` with `group_integration_points -minimal` also keeps
  its default positive rule (14 and 21 points); see [prism12](prism12.md) and
  [prism18](prism18.md).
- The `post_point_dof` of a recovered field interpolates the averaged nodal
  field, so it agrees with `node_dof`; see the difference `PPD` below.
- A `hex64` element and a `prism15` with `-minimal` are refused or replaced
  by the positive rule as described above.

## Differences with the Professional version

Each item is a row of
[DIVERGENCES-PROFESSIONAL.md](../DIVERGENCES-PROFESSIONAL.md).

- **Lumped mass of the `tet10`** (`TET10-HRZ`, deliberate divergence). The GNU
  lumps the `tet10` with positive HRZ masses, corner V/36 and mid-edge 4V/27.
  The Professional row-sums its 5-point rule and gets corner -V/20 and
  mid-edge V/5; the negative corner masses make a sudden-gravity column fail
  in its solver, while the GNU run is stable. Static results are the same.
- **Lumped mass of the `tria6`** (`TRIA6-HRZ`, deliberate divergence). The GNU
  lumps the `tria6` with positive HRZ masses for every `group_integration_points`
  value: plane corner A/19 and mid-side 16A/57, axisymmetric the r-weighted
  diagonal scaled to 2 pi A r_c. The Professional row-sums its rule, which
  gives zero corner masses in plane analysis and axisymmetric corner
  masses of both signs (`-pi/60` at r = 1, `pi/30` at r = 2 on the row's
  probe). The groundflow velocity and the condif absorption of a `tria6` use
  the same
  weight in the GNU. Static results are the same.
- **`post_point_dof` inside a `tet10`** (`TET10-PPOINT`, deliberate
  divergence). The GNU interpolates the 10 nodal values with the quadratic
  `tet10` shape functions; the Professional interpolates linearly from the 4
  corner nodes.
- **Integration points of the `prism6`** (`C75`, deliberate divergence). The
  GNU keeps 3 interior triangle points (2/3, 1/6, 1/6) times 2 Gauss levels,
  exact to degree 2 in the triangle, for the default, `-normal` and `-maximal`
  rules and also with inertia. The Professional samples the 3 triangle corners
  times 2 z levels, exact to degree 1 only. The GNU rule halves the bending
  error of a prism6 cantilever. Results agree where the stress is linear in
  the element; otherwise prism6 stresses and displacements differ slightly.
- **`prism15` with `group_integration_points -minimal`** (`C82`, deliberate
  divergence). The GNU keeps the positive 21-point rule. The 8-point rule of
  the Professional has a negative centroid weight and an indefinite element
  stiffness; see [prism15](prism15.md).
- **Point counts of `tria3` and `tet10` under `-maximal`** (`C83`, deliberate
  divergence from the manual). The manual speaks of 4 and 10 points without
  giving them. Both versions use the 3 nodes of the `tria3` and the 5 Keast
  points of the `tet10`; a positive 10-point tetrahedron rule exists but no
  version uses it. The axisymmetric `tria3` `-maximal` rule equals the
  Professional: 3 nodal points, and 1 centroid point in an element with a node
  on the axis.
- **`post_point_dof` of a recovered field** (`PPD`, deliberate divergence).
  The GNU interpolates the averaged nodal stress and strain field, so the post
  point is consistent with `node_dof`; the Professional uses an element-local
  recovered value. Targets on a recovered `post_point_dof` inherit the
  difference.
- **`number_of_integration_points`** (`NIP`, GNU extension). A
  GNU-only initialization record; the Professional rejects the name and sizes
  its storage with its own per-operation default.
- **Default factor of the `-reduced` rule** (`C80`). Without the
  `group_integration_method_reduced_factor` record the GNU uses the manual
  default 10 and the Professional uses 1; see
  [group_integration_method_reduced](group_integration_method_reduced.md).

## See also

- [nodal_stress_recovery](nodal_stress_recovery.md)
- [nodal_strain_recovery](nodal_strain_recovery.md)
- [group_integration_method_reduced](group_integration_method_reduced.md)
- [group_element_selective_reduced_integration](group_element_selective_reduced_integration.md)
- [inertia_apply](inertia_apply.md)
- [prism15](prism15.md), [prism12](prism12.md), [prism18](prism18.md)
- [post_point](post_point.md)

## History

- Initial integration rules and the axisymmetric 1-point restriction removed:
  F4 T4, 2026-10-09 (axisymmetric `quad4` 2 x 2 and `quad9` 3 x 3 Gauss;
  `tet10` 5-point Keast rule in place of the nodal rule, `tet10_2` sigzz -1).
- Axisymmetric element touching the symmetry axis integrated with Gauss under
  `-lobatto`: F4 T6f C71, 2026-10-13 (sfnet `tube1` NaN velocities).
- `group_integration_method -reduced` and its factor record: F4 T6f C80,
  2026-10-16; default factor 10 (manual) against 1 in the Professional,
  project owner 2026-10-16.
- `tria6` 7-point and 4-point rules, axisymmetric accepted: F4 T6f C66,
  2026-10-16; its `-minimal` indefiniteness noted by owner decision
  2026-10-17; its HRZ groundflow and condif weight C85, 2026-10-17.
- `prism6` `-minimal` 2-point rule: C76, 2026-10-16. `prism15` triangle
  points corrected and `-minimal` keeping 21 points: C82, 2026-10-16.
  `tet4` `-maximal` Keast rule: C67, 2026-10-16. Axisymmetric `tria3`
  `-maximal`: C83, 2026-10-16.
- `prism6` interior integration points kept: C75, project owner 2026-10-13.
- `tria6` lumped mass HRZ: TRIA6-HRZ, project owner 2026-10-16.
  `tet10` lumped mass HRZ: TET10-HRZ, project owner 2026-10-09.
  `post_point_dof` inside a `tet10`: TET10-PPOINT, project owner 2026-10-09.
- Nodal recovery in physical coordinates: F4 T6f K21, 2026-10-12 (`quad4`,
  2 x 2 `quad9`, closing C42) and F4 T6f C70, 2026-10-13 (3 x 3 `quad9`,
  `hex8`, `hex27`, `tet10`, `prism6`, axisymmetric on-axis `quad9`); the
  recovery operator cached per element since C70. Lobatto recovery C79,
  2026-10-13 (sfnet `tube1` node (1.25,0) sigxx -407.64). Bars and `quad16`
  rules C67, 2026-10-16. Convected stress absolute recovery C72, 2026-10-13.
- `post_point_dof` of recovered fields keeps the averaged nodal field: PPD,
  project owner 2026-11-25.
- `number_of_integration_points` added as a GNU extension: audit 1.1,
  2026-09-29.
