# node_force / node_inertia / node_slide / node_pressure overrides

## node_force

Discrete nodal force (manual Professional 6.887):
`node_force <index> <fx> <fy> <fz>` (components up to ndim). An
external load applied to the node every step: a positive component
pushes the node towards +x/+y/+z, as `force_point` and
`force_element_edge` and as the Professional. Requires
`materi_velocity`.

Sign fixed 2026-10-06 (BACKLOG C28): before, the GNU applied the force
in the opposite direction (1D bar, `node_force 2 1.0`: velx −2 instead
of +1; the "doubling" was the reversed load compressing the bar to
exactly zero length, a singular state). Verified against the Professional
02-08-2026 on 1D (bar2: velx +1), 2D (quad4: disx 2) and 3D (hex8:
disx 1) probes — identical. Inputs written for the old GNU sign must
flip their `node_force` values.

## node_inertia

Output record (manual 6.889), filled every step in one of two ways:

- **Material inertia applied** (`materi_velocity` and
  `control_inertia_apply -yes`, since 2026-12-10, = Professional): the
  record exists at every node, no declaration needed. It holds the
  material inertia force, minus the lumped material mass times the
  acceleration, per velocity direction, without the gravity share and
  without `node_mass`. Prescribed nodes hold 0. The records sum to
  `post_materi_inertia_summed`. Test `node_inertia_materi1`.
- **Otherwise** (inertia not applied): the record keeps its input
  values (= Professional since 2026-12-10, C179; before, the GNU filled
  a declared record at a `node_mass` node with `m*(a + g)`).

A `node_mass` never contributes to `node_inertia`.

## node_mass

Discrete nodal mass (manual 6.890): `node_mass <index> <mx> <my> <mz>`.
Its gravity load `m*g` (from `force_gravity`) always acts on the node,
downwards for a downward gravity. Its inertia `m*a` enters the equations
only when the inertia is applied (`inertia_apply` /
`control_inertia_apply -yes`, default `-no`); a static analysis sees the
mass as a gravity load only. Equal to the Professional 02-08-2026 since
2026-12-10 (C179: before, the GNU pushed the node mass upwards and
applied its inertia in static analyses too). Tests
`node_mass_gravity1` (inertia applied) and `node_mass_gravity2`
(static).

## node_static_pressure / node_dynamic_pressure / node_total_pressure

User overrides of the calculated pressures (manual 6.886/6.894/6.898):
when the record exists for a node, `post_calcul -static/-dynamic/-total`
uses that value instead of the one derived from the phreatic level.
Requires `groundflow_pressure`.

## node_slide

Additional slide membership (manual 6.893): `node_slide <index> <slide_number>`
makes the node a member of that sliding geometry EVEN IF the node is not
inside the `slide_geometry` itself; the plane normal still comes from
`slide_geometry`. GNU extension note: membership is additive (geometry
OR record), which also covers the Professional use.

## Example

```
node_mass 3  0. 2.0
node_force 3  0. -30.
node_inertia 3  0. 0.
```

Test `node_force_inertia`: with gravity (0,-10) the node 3 carries
`node_force` -30 plus the gravity load `m*g` = -20 of its node mass;
its vertical displacement -1.550005e-5 equals the Professional
02-08-2026 (retargeted 2026-12-10, C179; before, the target was the
GNU fill `node_inertia` = `m*(a + g)` = -20.11). Test
`test-2026/node_force_sign1`: unit quad4 bar, `node_force` (1, 0) at
the two free nodes gives disx 2 (= Professional).

## Differences with the Professional version

- `node_inertia`: the Professional record holds one value per dof (16
  in a 2D velocity/displacement/stress model), so an input record with
  ndim values is an error there; the GNU record holds ndim values
  (DIVERGENCES NODE-INERTIA).

Test `node_pressure`: `node_static_pressure 1 7.5` makes
`post_calcul -static` return 7.5 for node 1 (calculated: -2.0).
