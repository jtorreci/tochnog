# groundflow_phreatic_level

Defines the groundwater level (phreatic line) of a groundflow analysis
(manual Professional 2.4.1): the level where the pore water meets the free
air. The record holds either one value (a horizontal level) or a table of
`x y` (2D) / `x y z` (3D) points describing a non-horizontal phreatic line.

```
groundflow_phreatic_level <water_level>          (horizontal)
groundflow_phreatic_level <x0> <y0> <x1> <y1>    (2D table)
```

## Effect on the calculation

- The pressure dof `pres` holds the head in pressure units, as in the
  Professional: `pres = p_total + rho*g_vert*z`, so at every node
  `p_total = pres - rho*g_vert*z`, with `g_vert` the signed vertical
  gravity component (for example -10) and `z` the vertical coordinate.
  With the compression-negative pressure convention, `pres = -rho*|g|*H`,
  with `H = z + u/(rho*|g|)` the physical hydraulic head. A hydrostatic
  column below a level `z_L` has the uniform dof `rho*g_vert*z_L` (for
  example -50 for `rho = 2`, `g_vert = -10`, `z_L = 2.5`).
- The level only gives the static groundwater pressure used by the
  post-processing split (`post_calcul -groundflow_pressure
  -static_pressure`): `p_static = rho*g_vert*(level - z)` for the nodes
  covered by the level (capped to the atmospheric pressure). The dynamic
  pressure is `p_dynamic = p_total - p_static`
  (`post_calcul -groundflow_pressure -dynamic_pressure`).
- Inclined level (a table of several points): the same relations hold
  with the local level height `z_L(x)` of the point vertically below or
  above each node.
- Free surface / dry zone: nodes at or above the phreatic line are dry and
  carry no water pressure. The GNU bounds their dof to
  `pres = rho*g_vert*z_L` (the local level height `z_L(x)` under an
  inclined level), which is the Professional head on/above the phreatic
  line. This confines the saturated flow domain below the level; under an
  inclined level water seeps through the domain, as in the Professional
  (`groundflow_phreatic_inclined1`). Explicit pressure boundary conditions
  (`bounda_dof -pres` / `-topres`) win over this default.
- `groundflow_phreatic_project -yes` (manual 6.582, default `-no`): the
  dry nodes get the head of the nearest point of the level line (shortest
  distance, clamped to the end points of the line) instead of the point
  vertically below or above them (the dof is bounded to `rho*g_vert` times
  that projected height). 2D level lines only; with a 3D level
  table it stops with `Error: groundflow_phreatic_project -yes needs a 2D
  level line.` Tests `groundflow_phreatic_project1` (`-yes`),
  `groundflow_phreatic_project2` (`-no`), `groundflow_phreatic_project_error1`.
- `groundflow_phreatic_bounda -yes` / `-no` (manual 6.570): switches this
  free-surface condition on (`-yes`, the default, also when the record is
  absent, as in the Professional) or off (`-no`: only the explicit
  pressure boundary conditions hold). The GNU name
  `groundflow_phreaticlevel_bounda` also takes the older `-method1` (bound
  only the nodes on the level) and `-method2` (on and above the level),
  which prescribe `pres = rho*g*level` there (unchanged by K09).
- Use `groundflow_phreatic_level_multiple` when different parts of the
  domain have different levels.

## Differences with the Professional version

- With `groundflow_phreatic_bounda -no`, the Professional reports a total
  pressure of 0 at every node above the level; the GNU reports
  `p_total = pres - rho*g_vert*z` capped by `groundflow_total_pressure_limit`
  (for example -0.5 instead of 0 in `groundflow_phreatic_bounda2`). The
  heads (nodal dofs) are the same (DIVERGENCES PHREATIC-BOUNDA-NO-POST).
- `groundflow_phreatic_project -yes` with a 3D level table is an input
  error in the GNU.
- Before F5 T5 U3b an inclined level gave no flow in the GNU; it now gives
  the Professional seepage.
- The `pres` dof equals the Professional value (K09, 2026-11-25). Before,
  the GNU dof was the excess over the level hydrostatic (0 in a
  hydrostatic column); that quantity is now
  `post_calcul -groundflow_pressure -dynamic_pressure`.

## Example

```
groundflow_density 1.
force_gravity 0. -10.
groundflow_phreatic_level 0.25
bounda_dof 10 -lower_edge -topres
bounda_time 10 -10.
```

Soil column with the water table at 0.25 m and the total pore pressure -10 at
the bottom (`-topres` under a level keeps the load as dof, see
`bounda_dof`): the saturated zone (below 0.25) carries the prescribed flow
state, the zone above the level stays dry (p_total = 0). Verified against
the Professional on ground14/15/16 of the corpus.
