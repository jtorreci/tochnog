# convection_intpnt_apply (developer)

## Where

- Record: `CONVECTION_INTPNT_APPLY` (`tochnog.h`, appended before
  `LAST_DUMMY`), defined in `database.cc` next to
  `global_element_dof_from_node_dof` (INTEGER, length 1, no index).
- Pass: `convect_intpnt_state( double dtime )` at the end of `map.cc`, with
  the helpers `conv_ip_layout`, `conv_ip_shape`, `conv_ip_map`,
  `conv_ip_inverse`, `conv_ip_contains`, `conv_ip_locate` and
  `conv_ip_hull_weights`. The file already holds the point-location code
  of the mesh mapping, so no makefile changed.
- Hook: `top.cc`, at the start of every time step, after `step_start()` and
  before `db_version_copy( VERSION_NORMAL, VERSION_NEW )`. The step solves
  convection first, then the material update (Lie splitting). The output
  of the step is the state after its material update, consistent with the
  nodal stress recovered from the points during the step.

## Algorithm

1. Return at once unless the record is `-yes`, `materi_velocity` is a dof,
   `convection_apply_switch()` is on and `dtime > 0`. Without the record
   nothing else runs (byte-identical output).
2. Nodal convective velocity: `node_dof` velocity minus
   `node_remesh_velocity`, 0 in the directions that follow the material
   (`node_options_mesh`) and at nodes with `node_convection_apply -no`,
   as `general()` does for the nodal dofs.
3. Per element with an `element_intpnt_dof` record (interface groups
   skipped):
   - node coordinates and bounding box;
   - `pol()` for `h` at the points;
   - the iso coordinates of the points, from `h` and the iso coordinates
     of the nodes (Lagrange shape functions reproduce linear fields; the
     nodes sit at the Lobatto points for npol > 2, as in
     `interpolation_polynomial`);
   - the tensor grid of the points (unique iso values per direction, point
     index per grid cell). A non-tensor rule stops the calculation.
   - point coordinates and velocities (`h` times nodes);
   - a copy of the old values. An element with `element_dof_initialised`
     0 (start from `node_dof`, `global_element_dof_from_node_dof -yes`)
     gets `h` times `node_dof`, the value `elem.cc` would build, and is
     marked initialised after the pass, so the first step is convected too.
4. Per point: foot x* = x_ip - v dt; located with `conv_ip_locate` (own
   element, then three layers of node neighbours, then every element;
   `conv_ip_contains`: bounding box, Newton inverse map, |iso| <= 1 +
   1e-9). Not found: the point keeps its value (inflow).
5. Weights at x* in the element f that contains it:
   - inside the point hull of f in every direction: tensor-linear weights
     over the grid of f (`conv_ip_hull_weights`);
   - otherwise, for the set D of directions where x* lies between the hull
     and a face: for each subset S of D the neighbour reached by crossing
     the faces in S (the f map at iso +-(1 + 1e-6) in those directions,
     extrapolated, then located with f excluded). For each d in D the
     share t_d = a/(a + b), with a the distance from x* to the own hull
     (only d clamped) and b the distance from x* to the hull of the
     neighbour across d (Newton inverse in the neighbour, all directions
     clamped). The subset S gets prod t_d (d in S) times prod (1 - t_d)
     (d not in S) and the hull weights of its element at x*. A missing
     neighbour (boundary) or a failed inverse falls back to f.
   - On a structured mesh this is the tensor-linear interpolation over the
     lattice of all points (2D prototype, odd/tasks L7).
6. New value = sum of weights times old values, for every non-principal
   dof (`dof_principal < 0`); the principal dofs come from the nodes
   anyway. Written into `element_intpnt_dof` (VERSION_NORMAL) after all
   points are computed (the pass reads only the copy).

## Hardcoded parameters

- `CONV_IP_EPS_INSIDE` 1e-9: iso tolerance of the point-in-element test.
- `CONV_IP_EPS_CROSS` 1e-6: iso offset beyond a face to find a neighbour.
- `CONV_IP_EPS_NEWTON` 1e-12, `CONV_IP_MAX_NEWTON` 50: inverse map.
- Bounding-box tolerance 1e-6 of the element size; grid tolerance 1e-9.
- Three layers of node neighbours before the full search.

## Verification

No Professional reference (the Professional does not convect the state).
Prototypes and probes (odd/tasks/c73-convect-intpnt-state.md L6-L8):

- 1D strip (C72 rig): exact at 1 and 2 elements per step; pulse peak 0.88
  at 0.4 element per step, 0.68 at 0.1; v = 0 identity.
- 2D 24 x 24 quad4, velocity (1, 0.5), structured and distorted (20 %),
  pulse sigma 0.8 (1.6 elements): centre of the pulse within 0.06 of the
  exact one at CFL 0.25 to 2; L1 error 0.05 to 0.16 at CFL 1 and 2, 0.32 at
  0.5, 0.63 at 0.05 (diffusion of the linear step).
- 3D 22 x 14 x 14 hex8, distorted 15 %, CFL 0.2 to 1: centre within 0.04 of
  the exact one; L1 error 0.17 to 0.42.
- A first version left the elements of the last neighbour layer untested in
  the point search (marked as visited): on the distorted 2D mesh at CFL 2
  some points kept their value (L1 error 0.41, now 0.11).
- Tests: `convection_intpnt_apply1`, `_step1`, `_rest1`, `_2d1`, `_hex1`,
  `_tria1` (test-2026).

## Pending

- Triangles, tetrahedra and prisms (needs a different bridge: no tensor
  point grid).
- The side records (`element_intpnt_materi_stress_effective`, undrained
  pressure, `element_intpnt_materi_plasti_hardsoil_gammap_initial`) and the
  in-memory `materi_ip_stress` (C93) are not convected.
- The search is serial; large meshes could use the map cache (`map.cc`)
  and a thread pool.
- Higher-order foot (a second-order characteristic) and a less diffusive
  interpolation (quadratic over the point lattice) are possible upgrades.
