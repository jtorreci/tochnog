# C73: semi-Lagrangian convection of the integration-point state (opt-in)

Objective: on a mesh fixed in space with `convection_apply -yes`, carry the integration-point state of history
materials with the material flow (BACKLOG C73). Branch `feat/c73-convect-intpnt-state` (stacked on
`docs/c203-lade-corner-limitation`). Delivery: ask-on-risk, work-unit commits. Runner: `scripts/build_safe.sh` (suite)
plus focused probes; no Professional reference (the Professional does not convect the state).

## Specs

- S1 (L2) "el opcional apagado por defecto, claramente sí". A new record enables the convection of the
  integration-point state; it is off by default. Without it every model is byte-identical to the previous binary.
  Suggested name: `convection_intpnt_apply -yes|-no` (assumption).
- S2 (L4) "intentemos A, sí, aunque mantengo reservas. Si no funciona, revertimos a B o C". Method A, semi-Lagrangian:
  after each converged step, every integration point takes the state at the foot of its characteristic,
  x* = x_ip - v(x_ip) dt, from the old (pre-convection) state.
  - Fallback if A does not work: B (convect a recovered nodal field and interpolate back) or C (local correction
    -dt v . grad q). The decision to fall back is the owner's.
- S3 (L8, replaces the L3 proposal that L6 showed stalls) "sí, híbrido dirección por dirección con bar, quad y hex".
  The value at x* is interpolated over the integration points of the element that contains x* (A); in the zone
  between its IP hull and a face it is bridged, direction by direction, with the IP hull of the neighbour across
  that face (and the diagonal neighbours at corners) (the C part). All weights are non-negative:
  - with v = 0 the state is unchanged (identity);
  - the result is a convex combination of old point values (no overshoot).
- S7 (L8) Elements: bar, quad and hex (tensor Lagrange) with tensor point rules. Another solid element type in a
  model with the record on stops the calculation with a clear error.
- S4 (assumption) Inflow: when x* lies outside the mesh, the point keeps its value.
- S5 (assumption) Only the components of v along dimensions whose mesh is `-fixed_in_space` move the foot point.
- S6 (standing rule) Docs (user + developer pages, README indexes), DIVERGENCES (class C: GNU extension, the
  Professional does not convect the state), BACKLOG C73, SEGUIMIENTO row in a separate docs(tracking) commit.

- S8 (L10) "vamos con triángulos, tetraedros y prismas en C73". The record also works with triangles, tetrahedra
  and prisms (every point rule of pol()), on branch `feat/c73-simplex-prism`:
  - inside the point hull of an element: linear interpolation over a Delaunay triangulation of its points
    (computed once per point rule, in the pol() iso coordinates);
  - outside it (L11): linear interpolation on a local Delaunay simplex of the nearest points of the element and its
    node neighbours that contains the foot; successive face bridges when no simplex contains it (mesh boundary);
  - a mesh with any non-tensor element uses this general path for every element (assumption).

- S9 (L12) "pues vamos" (the side records): the undrained pressure, the damage effective stress and the hardsoil
  initial gammap are carried with the same weights as the point state, on branch `feat/c73-side-records`.

## Tasks

| ID | Specs | Route | Status | Commit |
|---|---|---|---|---|
| T1 | S1 | inline | done | feature commit |
| T2 | S2-S5, S7 | inline | done | feature commit |
| T3 | S1-S5, S7 | inline | done | feature commit |
| T4 | S6 | inline | done | feature + docs(tracking) commits |
| T5 | S8 | inline | done | f9bd10c |
| T6 | S8, S6 | inline | done | feature + docs(tracking) commits |
| T7 | S9, S6 | inline | done | feature commit |

- T1: the record (enum at the end of `tochnog.h` before LAST_DUMMY, `database.cc` definition), read once per step.
- T2: the convection pass in `top.cc` after `db_version_copy(VERSION_NEW, VERSION_NORMAL)`: snapshot of the old
  `ELEMENT_INTPNT_DOF`, IP coordinate and velocity, foot point located with `point_el` (+ map cache), non-negative
  weights from the per-element IP fit, write back. Side records (`ELEMENT_INTPNT_MATERI_STRESS_EFFECTIVE`,
  undrained pressure, hardsoil gammap initial, `materi_ip_stress`) listed as pending if not done.
- T3: tests: pulse carried on the C72 rig (`convected_stress_recovery1` with the record: the pulse moves with v);
  v = 0 identity; a plastic state stays admissible; default off unchanged.
- T4: docs and tracking.

## Log

- L1 (2026-12-19) "vamos con ellos" (remaining backlog: C207 residual, C203, C73).
- L2 (2026-12-19) Owner on C73: "vamos a intentar implementarlo"; then "el opcional apagado por defecto, claramente
  sí. En cuanto a A, las tres opciones me gustan. Creo que la corrección local es la que menos error propaga, porque
  toma la definición de derivada convectiva, y la B es que ya usa lo que convecta en el código ¿por qué te gusta la
  semi-lagrangiana?"
- L3 (2026-12-19) Answer: C does not pass information between elements when grad q uses the element's own points,
  and forward Euler with a central gradient is unstable (upwind: diffusive, CFL < 1); B smooths the state every step
  even with v = 0 (IP -> node -> IP round trip) and the nodal extrapolation can overshoot; A is the material
  derivative integrated along the characteristic, stable for any CFL, identity at v = 0, monotone with non-negative
  weights.
- L4 (2026-12-19) Owner: "intentemos A, sí, aunque mantengo reservas. Si no funciona, revertimos a B o C".
- L5 Map (explorer, 2026-12-19): state in `ELEMENT_INTPNT_DOF` (npoint*nuknwn), restored at `elem.cc:800-839` when
  `ELEMENT_DOF_INITIALISED`; commit at `top.cc:1170` (serial); `point_el()` `point_el.cc:86`, map cache
  `map.cc:24-120`; IP fit `recovery_fit_shape` / `recovery_fit_build` `miscel.cc:574/786`; IP coordinates
  `element_intpnt_set()` `polynom.cc:1388`; db PUT may not allocate inside a parallel loop.
- L6 (2026-12-19) 1D prototype (`proto1d.py` in the session scratchpad; 40 bar elements, 2 Gauss points each, v 1,
  sin^2 pulse 8 elements wide carried 20 elements; error = L1 / L1 of the exact pulse; c = centre, exact 28.00):

  | Scheme | CFL 0.05 | 0.2 | 0.5 | 1.0 | 2.5 | v = 0 |
  |---|---|---|---|---|---|---|
  | M1 A within the element (IP hull, as proposed in L3) | stalls (c 8.29) | stalls | 0.241 | 0.000 | 0.057 | identity |
  | M3 B (nodal projection, interpolate back) | 1.827 | 1.143 | 0.932 | 0.643 | 0.396 | smooths (0.048) |
  | M4 A across elements (linear on the IP lattice) | 0.761 | 0.620 | 0.241 | 0.000 | 0.057 | identity |
  | M5 C upwind on the IP lattice | 0.761 | 0.620 | unstable | unstable | unstable | identity |
  | M2 A increment q + Q(x*) - Q(x_ip), Q nodal projection, neighbour range limiter | 0.753 | 0.866 | 0.645 | 0.592 | 0.505 | identity |

  - M1 does not work: the foot of a point near the upstream face stays in the clamped zone of its own element for
    CFL below about 0.42, and the state never moves. S3 as written is therefore wrong.
  - M4 = M5 for CFL below 1 (linear semi-Lagrangian is the upwind scheme there); M4 is stable beyond. M4 needs a
    linear interpolation over the integration points of several elements (an IP triangulation in 2D / 3D).
  - M2 works on any mesh with the existing ingredients (lumped nodal projection, shape functions at x*), close to
    M4 for small CFL, more diffusive for large CFL; without the limiter it overshoots (peak 1.21).
- L7 (2026-12-19) Owner: "¿y si hacemos un híbrido y usamos A pero corregimos con C?". 2D prototype (`proto2d.py`,
  40x40 quad4, 2x2 Gauss, v (1, 0.5), Gaussian pulse sigma 2 carried (16, 8); error as in L6; exact centre (26, 18)):

  | Scheme | CFL_x 0.1 | 0.4 | 1.0 | 2.0 |
  |---|---|---|---|---|
  | A within the element | stalls (c 10.3, 10.3) | 1.895 (y stalls) | 0.069 | 0.000 |
  | Hybrid: A in the IP hull, outside it a blend with the hull of the neighbour across the face (the C part) | 0.861 (c 26.3, 16.0) | 0.319 | 0.069 | 0.000 |
  | Bilinear on the global IP lattice (reference) | 0.588 | 0.313 | 0.069 | 0.000 |

  - The hybrid fixes the stall. With one neighbour (the face in the direction x* - P1) the slow y component lags
    at CFL_y 0.05 (centre y 16.0 instead of 18.0): at a corner of the gap zone it must bridge each violated iso
    direction (and the diagonal neighbour); that per-direction bridge is the lattice reference on a structured mesh.
- L8 (2026-12-19) Owner: "sí, híbrido dirección por dirección con bar, quad y hex".
- L9 (2026-12-19) Implemented in `map.cc` `convect_intpnt_state()` (hook `top.cc` before
  `db_version_copy(VERSION_NORMAL, VERSION_NEW)`); points not yet initialised are built from `node_dof` so the first
  step is convected. Bug found by the distorted 2D probe at CFL 2: the last neighbour layer of the search was marked
  but never tested (points kept their value, L1 error 0.41 -> 0.11 after the fix). Probes: 1D exact at CFL 1 and 2,
  v = 0 identity; 2D / 3D centres within 0.06 / 0.04; the inflow points keep feeding their state (documented).
  Tests `convection_intpnt_apply1`, `_step1`, `_rest1`, `_2d1`, `_hex1`, `_tria1`: RED on master (record unknown),
  GREEN on the branch. Suite 1966 OK / 0 FALLO (226/226 runs), audit 0. Differential: 6 convection models without
  the record byte-identical to master e9f2fa1. Unit of about 470 authored lines (one behaviour with its tests and
  docs; not split).

- L10 (2026-12-19) Owner after the merge (620348e): "vamos con triángulos, tetraedros y prismas en C73". Rules in
  pol(): tria3 1 / 3 (nodal), tria6 7 / 4, tet4 1 / 5, tet10 5, prism6 6 / 2, prism12 / 15 / 18 (iso coordinates
  affine to the reference cell, `pol_iso_used`). T5: general path in map.cc; T6: tests and docs.
- L11 (2026-12-19) General path measured (probes in scratch c73/r2, r4, t5): a 1/distance blend of the neighbour hulls
  overshot (quad CFL 0.1 centre +0.33); a single bridge along the ray lagged the transverse direction (y 30 %);
  clamped barycentrics are not the nearest hull point (fixed: projection on faces / edges / vertices); successive
  bridges reached the tensor path on quads but 1-point triangles lagged at CFL 0.1 (L1 1.0 vs 0.78 for a global
  Delaunay of the centroids, scipy). Final: local Delaunay simplex among the 12 / 16 nearest points of the element and
  its node neighbours, bridges only as the boundary fallback: quad4 = tensor path within 1 %; tria3 1 point
  0.79 / 0.63 / 0.40 vs global Delaunay 0.76 / 0.62 / 0.40 (CFL 0.2 / 0.5 / 1); tet4 1 point 0.90 / 0.72 / 0.53 vs
  0.87 / 0.73 / 0.55; prism6, tet4 -maximal, hex8 0.34 to 0.65; tria6 / tet10 0.03 to 0.22. Prisms first did not move:
  `point_el()` bounds its finite-difference prism Newton by eps_iso times the size, 1e-9 unreachable; the general
  path passes 1e-3 (its default). CFL-1 strip rigs: tria3 / tet4 shift exactly (= record-off values 2 units
  upstream), prism6 within 1e-5, mixed quad4 + tria3 exact on the quads. Tests `_tria1` (was the error),
  `_tet1`, `_prism1`, `_mixed1`, `_tria_2d1`; all 10 C73 tests pass; audit 0.
- L12 (2026-12-19) Owner after merge 92e1763: "pues vamos" (side records). `conv_ip_side_records` in map.cc. Probe
  pitfall: an undrained pressure pulse makes forces, the velocity stops being uniform unless prescribed at every node.
  CFL-1 strip: undrained pressure and gammap move exactly 8 elements; damage (d 0.5, Mazars without growth) stress
  pulse 0.25 / 0.5 / 0.25 at 3.5 / 4 / 4.5; master 92e1763 leaves it near 2.25 (stale effective stress). Tests
  `_undrained1`, `_gammap1`, `_damage1`: RED on master, GREEN here; a wrong target value fails (rc 1). Audit 0.
