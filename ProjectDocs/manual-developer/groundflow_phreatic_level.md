# groundflow_phreatic_level — developer

## Files and functions

- `database.cc` — record `GROUNDFLOW_PHREATICLEVEL` (DOUBLE, variable,
  no_index 1, class GROUNDFLOW) + `GROUNDFLOW_PHREATICLEVEL_N` (the 3D table
  layout). The single level is the `groundflow_phreaticlevel` GNU record
  (registered since sfnet 2014) under its Professional name alias
  (`db_number`).
- `groundfl.cc`:
  - `groundflow_phreatic_coord()` — evaluates the level at a node
    (constant or `table_xy`/`table_xyz`) and returns location/static/total:
    `static = rho*g_vert*(level - coord_vertical)` (clamped to
    `pressure_atmospheric`, default 0) and `total = pres - rho*g_vert*z`
    at every node (K09: the `pres` dof is the Professional head in pressure
    units, `pres = p_total + rho*g_vert*z`, `g_vert` the signed vertical
    gravity component). The level gives ONLY the static part; the dynamic
    pressure is `total - static`.
  - `groundflow_phreatic_apply()` — free-surface/dry-zone bounding (below).

## Implementation details

- Free-surface condition (added 2026-09-05): when a SINGLE
  `groundflow_phreatic_level` is active (and no
  `groundflow_phreatic_level_multiple`), `groundflow_phreatic_apply()`
  bounds the pres dof to `rho*g_vert*z_L` at every node with
  `coord_vertical >= level - EPS_COORD` (constant or table level per node;
  `z_L` the local level height). Rationale: the Professional head on/above
  the phreatic line is `h = rho*g*level`, and the dry condition
  `p_total = 0` is enforced at the level row. Before K09 (2026-11-25) the
  GNU bounded the dof to 0 (its dof was the excess over the level
  hydrostatic). The bound gives the saturated flow domain its free-surface
  Dirichlet at the level row, making the pressure solve well-posed (without
  it the mesh above the level is only connected to the bottom Dirichlet and
  the coupled solve breaks down / oscillates).
- Ordering: `bounda()` zeroes `NODE_BOUNDED`, calls
  `groundflow_phreatic_apply()` (free surface first) and applies the
  bounda_dof records afterwards, so explicit `-pres`/`-topres` bounds win.
- `groundflow_phreatic_bounda` (manual 6.570, alias in `db_number()`,
  F5 T5 U1b) is read first in `groundflow_phreatic_apply()`: its default is
  `-YES` (record absent included, measured on the Professional 02-08-2026:
  absent and `-yes` give the same `.dbs`); `-NO` skips the free-surface
  block, so only bounda_dof bounds remain. Tests
  `groundflow_phreatic_bounda1` (`-yes`) and `_bounda2` (`-no`).
- The legacy `groundflow_phreaticlevel_bounda` METHODS 1/2 (explicit head
  prescription `pres = rho*g*location`, unchanged by K09) are untouched and take precedence
  over the automatic free surface when the record is present (they bound the
  same nodes with the same bounded flag).
- Inclined single level (F5 T5 U3b, 2026-11-15): the free-surface block
  bounds the dry nodes to `pres = rho*g_vert*z_head`, with `z_head` the
  level above the node, and `groundflow_phreatic_coord()` uses the same
  `total = pres - rho*g_vert*z` with the local static pressure. The element
  Darcy terms use `grad(pres)`, so the dof must be a true head: bounding a
  constant under an inclined level gave a hydrostatic field without flow.
  Until K09 (2026-11-25) this used a shifted head (helper
  `groundflow_phreatic_level_reference`, `z_ref` the first table height),
  now removed. Measured on the Professional 02-08-2026 (2x3 quad4, level
  `0 1 2 2.5`, `groundflow_phreatic_inclined1`): the total pressures match
  to 1e-6; `groundflow_pres_head3` checks the dof itself.
- `groundflow_phreatic_project` (manual 6.582, record
  `GROUNDFLOW_PHREATIC_PROJECT`, INTEGER, no index): with `-yes` and a 2D
  level line, `z_head` = `groundflow_phreatic_project_height()`, the
  height of the nearest point over all segments (parameter clamped to
  [0,1]); the dry node is bounded to `rho*g_vert*z_head`. Measured on the Professional: node (0,3) under (0,1)-(2,2.5)
  gets head -1.72 (point (0.96,1.72)); node (2,3) the end point 2.5. A 3D
  table with `-yes` stops (not measured on the Professional). Words other
  than `-yes`/`-no` are `db_error`.
- The multiple-level family is separate (per-element-group ownership +
  `_static`), intentionally NOT touched by this branch.

## Verification

- ground3 (level at the top of the mesh, no flow): unchanged rc=0.
- ground13 (no level; static-height region): rc=0 with node values identical
  to the Professional (pres uniform, to_pres/st_pres/dy_pres).
- ground14/15/16 (level 0.25 + -topres): the dry zone is bounded (pres
  `rho*g_vert*0.25` = -2.5 above the level since K09, 0 before), the
  bottom bound keeps the load -10 as dof (-7.5 before K09) and the
  saturated zone converges to the linear
  dynamic-pressure field; the piping/lifting targets (2.3333/2.0) are
  reproduced exactly once the coupled consolidation state reaches the
  drained steady field (~2000 s in the GNU; see SEGUIMIENTO for the
  remaining 1 s-window discrepancy of the u-p coupling).
- K09 (2026-11-25): `validation-suite/test-2026/groundflow_pres_head1..4.dat`
  (hydrostatic column; prescribed head; inclined level; two levels by
  element group), targets from the Professional: a hydrostatic column below
  `z_L` has the uniform dof `rho*g_vert*z_L` (-50 for rho 2, g -10,
  z_L 2.5).
