# force_edge / force_volume aliases + control_materi gates (developer)

## Prefix translation — the critical placement

First attempt translated the keyword in input.cc right before
`idat = db_number(str)`. BROKEN: the end-of-values detection of
variable-length records also calls db_number (input.cc stops reading
values when db_number(str)>=0). With the Professional name that check
returned -1, the parser tried to read `force_volume` as a double and
died with "Problem reading : bounda_time". FIX: the translation lives
INSIDE db_number (database.cc) so every caller sees it. Rule: keyword
aliases must resolve at the db_number level, never at a single call
site.

## Files

- tochnog.h / tochnog-mod.h: 24 new enums (edge/water/volume variants +
  13 CONTROL_MATERI_*), 1080 in sync.
- database.cc: 24 registrations; db_number prefix translation.
- area.cc: force_edge_companion helper (element/group/side/node/
  element_node per family; -1 = not available), element-level
  restriction block + node-level checks and node_factor application in
  the three force branches; water_factor in the water branch.
- force.cc: _element/_element_group restriction in
  force_element_volume.
- general.cc: control_materi_gate_off(item) — reads ICONTROL-indexed
  switch, 1 when -no.
- viscosit.cc / damage.cc / stress.cc: the five wired gates (viscosity,
  damage+failure, updated [-no direction only], plasti_tension,
  plasti_visco). The updated_apply gate sits at the single
  GROUP_MATERI_MEMORY read of set_stress (canonical point).

## Spatial factor coordinates (C39-UPD2, 2026-11-28)

- `area.cc` `edge_factor_coord(inod, current)`: returns
  `node_start_refined` of the node (the reference coordinates) or the
  current coordinates when the node has no reference record. Used for
  `FORCE_ELEMENT_EDGE_FACTOR` (also its `_multi_linear_factor_x`, read
  through the same `force_factor()` call) and
  `FORCE_ELEMENT_EDGE_NORMAL_FACTOR`.
- Not changed: `force_volume_factor` (`force.cc`, current coordinates =
  Professional), `force_edge_water` depth and `force_edge_water_factor`,
  `force_edge_projected_factor`, `support_edge_normal_factor` and the
  flux companions (current coordinates; only the water depth was
  measured: class D WATER-EDGE-REFERENCE).
- The side direction and length come from `new_coord` (current: follower
  `force_edge_normal`, current length; both = Professional). The side
  normal of a linear side is the chord of its end nodes. Quadratic sides
  (3-node edge, 9-node `-hex27` face; C135 / C154, 2026-11-29):
  `area.cc` `quadratic_side_integrals` integrates with 4 (4x4) Gauss points
  on `new_coord` and returns per side node w_k = int( N_k |J| ), the vector
  int( N_k n |J| ) (oriented by the chord normal) and its unit vector.
  `force_edge` and the scalar flux / convection loads use w_k (`ar` = 1);
  `force_edge_normal` uses the vector itself (exact resultant; class D
  C135-EDGE-NORMAL); `support_edge_normal` uses the unit vector. The
  axisymmetric factor stays 2 pi r_k at the node. Other side shapes
  (`-tria6` faces, `-tet10`) keep the lumped scheme.
- Evidence: rigid-translation probes with factor 1 + y (Professional keeps
  1e5 * 1.006; the GNU before the fix gave 4.0e5 / -2.0e5) and the
  Professional test `update2` (end moment 0.5 - 0.1 y: net axial force
  -1e6 * u at the moved y, divergence).

## Verification (suite 91/91)

fedge_alias (pure Professional syntax, sigxx 5.0), fedge_restrict
(_element off-geometry -> disx 0; needs derivatives+displacement+
total_linear), fvol_elem (group restriction: 0.5/0.0), cmat_gate
(tension cutoff ignored -> linear -88.4 vs capped ~1; A/B fails without
the gate).

C135 (2026-11-29): `force_edge_quad9_curved1`, `force_edge_hex27_curved1`
(= Professional to 1e-10), `force_edge_normal_quad9_curved1`,
`force_edge_normal_hex27_curved1` (targets = the same models loaded by the
analytic nodal forces p * int( N_k n dA )); all four RED on the previous
build. Professional `other/map1` disz(1245) -1.901754e-05 (not in the
suite: Professional file).

## force_edge_projected (Sprint 9 lote 2)

Master as area.cc type 9 (MTYPES 10) with the full companion set in
force_edge_companion (incl. _node_factor). The projection: ph/pv from
the linear field at the NODE coordinates; vd normalized (fallback
(0,-1,0)); hd = tunnel x vd (2D: (-vd_y, vd_x, 0)); ndothd/ndotvd/
tdothd/tdotvd explicit inner products (the first draft accumulated
n2/t2 inside a loop with a dimensionally WRONG scalar — always compute
t·σ·n as ph(t.hd)(n.hd) + pv(t.vd)(n.vd)). Tangent from the outward
normal (2D rotation). The load sign follows the force_edge_normal
convention (positive pushes along +n, i.e. outward into the void).

Test gotcha (bit twice now): quad4 Z-convention — node 3 is TOP-LEFT,
node 4 TOP-RIGHT. A crossed mesh gives sigxx=0 mysteries and
"-ra 2 3" velx constrains bottom-right + top-LEFT (crossed). Verified
with force_edge_normal on the same mesh first (known-good family) to
separate test bugs from feature bugs.

Verification: fproj_tunnel (sigxx=10 ph exact on the vertical wall,
sigyy=20 pv on the horizontal wall; 2:1 ratio discriminates the
projection from a uniform pressure). Suite 92/92.

## Lote 3 (data family + solver aliases)

- data_activate/data_delete: time-gated loops in data() BEFORE the
  control_data_* blocks (same destructive patterns). EPS_TIME gate.
- data_ignore: input.cc, right after idat resolution — the record loop
  condition `while(strcmp(str,"end_data"))` re-tests str, so consuming
  until db_number>=0 and `continue` handles both the next keyword and
  end_data. GOTCHAS: the ignored item enum is stored NEGATIVE
  (match -idat), and the data_ignore record must precede the records it
  ignores (it is evaluated while reading).
- db_number explicit aliases: control_solver→control_options_solver,
  control_solver_bicg_error→control_options_solver_bicg_error,
  axisymmetric→group_axisymmetric, bounda_print_mesh_dof*→print_mesh_dof*.
- control_solver_bicg_stop -no: wired in so_bicg.cc (warn+continue
  instead of exit; GET_IF_EXISTS only — safe in the solver context).
- print_mesh_dof: one-shot dump in data() (static flag), file
  print_mesh_dof.dat; _geometry filter via geometry(); _values
  registered but unused by the dump (documented).
- DATA has no data_class — the data_* records use CONTROL.

## Record layout of force_element_edge (variable length)

data_length[FORCE_ELEMENT_EDGE] = nprinc (storage width, dynamic) with
fixed_length = 0: inputs give 1..nprinc values. The consumption loop in
area.cc maps the stored values onto the PRINCIPAL dofs in order and
STOPS at the stored length (guard `iprinc>=ldum`, where ldum = db_len
of the record): a 3-value record loads only the three velocity dofs and
never reads past the stored values. Professional force_edge (6.454)
carries one value per direction, so coupled runs with 4 principal dofs
(velx y z + pres) load only the velocities. Force tests with exactly
nprinc values (legacy) are unchanged.
