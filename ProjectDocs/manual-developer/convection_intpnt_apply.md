# convection_intpnt_apply (developer)

## Where

- Record: `CONVECTION_INTPNT_APPLY` (`tochnog.h`, appended before
  `LAST_DUMMY`), defined in `database.cc` next to
  `global_element_dof_from_node_dof` (INTEGER, length 1, no index).
- Pass: `convect_intpnt_state( double dtime )` at the end of `map.cc`, with
  the helpers `conv_ip_layout`, `conv_ip_shape`, `conv_ip_map`,
  `conv_ip_inverse`, `conv_ip_contains`, `conv_ip_locate` and
  `conv_ip_hull_weights` (tensor path), `conv_ip_solve`,
  `conv_ip_rule_index`, `conv_ip_bary`, `conv_ip_hull_eval`,
  `conv_ip_patch_weights` and `conv_ip_general_weights` (general path).
  `pol_iso_points()` (`polynom.cc`) returns the iso coordinates of the
  points of the last `pol()` call (`pol_iso_used`). The file already holds the point-location code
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
     index per grid cell), for bar / quad / hex with a tensor rule;
   - every element (general path): the point rule from `pol_iso_points()`,
     its Delaunay triangulation in iso coordinates (`conv_ip_rule_index`,
     cached per rule: every (ndim+1)-subset with an empty circumsphere), the
     physical point coordinates and the centroid. Elements that are neither
     tensor nor `element_intpnt_supported()` are skipped.
   - point coordinates and velocities (`h` times nodes);
   - a copy of the old values. An element with `element_dof_initialised`
     0 (start from `node_dof`, `global_element_dof_from_node_dof -yes`)
     gets `h` times `node_dof`, the value `elem.cc` would build, and is
     marked initialised after the pass, so the first step is convected too.
4. Per point: foot x* = x_ip - v dt; located with `conv_ip_locate` (own
   element, then three layers of node neighbours, then every element;
   `conv_ip_contains`: bounding box, Newton inverse map, |iso| <= 1 +
   1e-9). Not found: the point keeps its value (inflow).
5. Weights at x* in the element f that contains it. Tensor path (every
   element of the mesh tensor):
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

   General path (any triangle, tetrahedron or prism in the mesh; every
   element, quads and hexes included), `conv_ip_general_weights`:
   - the nearest point of the point hull of f (`conv_ip_hull_eval`: the
     orthogonal projection on the faces, edges and vertices of the simplices
     of the rule, physical coordinates); at distance 0 the linear weights of
     the simplex that holds x*;
   - otherwise (gap between the hull and the element boundary)
     `conv_ip_patch_weights`: candidates are the points of f and of its node
     neighbours; among the `CONV_IP_PATCH` nearest to x* (12 in 2D, 16 in
     3D), every simplex that contains x* (non-degenerate) is a candidate;
     one with no other candidate inside its circumsphere wins (local
     Delaunay), else the smallest circumradius;
   - no such simplex (mesh boundary): successive face bridges, at most
     ndim: march from x* along x* - X (X the represented point, first the
     nearest hull point of f) until a node neighbour not used yet holds the
     march point; blend with b/(a+b), a/(a+b), a = |x* - X|, b the distance
     along the bridge to the nearest hull point of the neighbour (the plain
     distance when that point is off the bridge axis); no neighbour: the
     clamped hull of f.
6. New value = sum of weights times old values, for every non-principal
   dof (`dof_principal < 0`); the principal dofs come from the nodes
   anyway. Written into `element_intpnt_dof` (VERSION_NORMAL) after all
   points are computed (the pass reads only the copy).
7. Side records (`conv_ip_side_records`, same weights, VERSION_NORMAL
   before the step-start version copy): `element_intpnt_materi_undrained_pressure`
   (weighted sum, 0 from elements without the record);
   `element_intpnt_materi_stress_effective` (weighted sum of the 6
   stresses; a contributor with flag 0 gives its stress dofs
   `stres_indx + c*nder`, as `materi()` would take them; flag 1 when any
   contributor has it); `element_intpnt_materi_plasti_hardsoil_gammap_initial`
   (per element: weighted sum over contributors >= 0 normalised by their
   weight, mean over the points of the element; points without a foot keep
   the own value; an element still at the sentinel -1 is not written).

## Hardcoded parameters

- `CONV_IP_EPS_INSIDE` 1e-9: iso tolerance of the point-in-element test.
- `CONV_IP_EPS_CROSS` 1e-6: iso offset beyond a face to find a neighbour.
- `CONV_IP_EPS_NEWTON` 1e-12, `CONV_IP_MAX_NEWTON` 50: inverse map.
- Bounding-box tolerance 1e-6 of the element size; grid tolerance 1e-9.
- Three layers of node neighbours before the full search.
- General path: `CONV_IP_PATCH` 12 (2D) / 16 (3D) candidate points;
  `CONV_IP_MARCH` 16 march steps per element size; `CONV_IP_AXIS` 0.1
  (off-axis limit of a bridge); `CONV_IP_EPS_POINT_EL` 1e-3, the
  `point_el()` tolerance for non-tensor elements (its prism Newton uses
  finite differences: 1e-9 is out of reach); simplex volume tolerance
  1e-10 size^ndim; circumsphere tolerance 1e-9.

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
- General path (L10-L11): on the 24 x 24 quad4 meshes it equals the tensor
  path within 1 % (L1 0.56 / 0.11 / 0.05 at CFL 0.1 / 0.5 / 1). tria3 with
  1 point equals a global Delaunay interpolation of the centroids (scipy):
  L1 0.79 / 0.63 / 0.40 against 0.76 / 0.62 / 0.40; tet4 with 1 point
  0.90 / 0.72 / 0.53 against 0.87 / 0.73 / 0.55. prism6 and tet4 -maximal
  as good as hex8 (L1 0.34 to 0.65); tria6 and tet10 0.03 to 0.22.
- Tests: `convection_intpnt_apply1`, `_step1`, `_rest1`, `_2d1`, `_hex1`,
  `_tria1`, `_tet1`, `_prism1`, `_mixed1`, `_tria_2d1`, `_undrained1`,
  `_gammap1`, `_damage1` (test-2026). Side records: the three records move
  exactly 8 elements on the CFL-1 strip; on master 92e1763 the damage
  stress stays near x = 2.25 (stale effective stress).

## Pending

- The in-memory `materi_ip_stress` (C93) is not convected.
- The hardsoil gammap 1e10 clamp ("beyond the asymptote") blends like any
  value.
- The general path tests up to C(16, 4) = 1820 simplices for a foot in
  the gap in 3D (tet4 with 5 points: 23 000 points, 40 steps, 2 min).
- The search is serial; large meshes could use the map cache (`map.cc`)
  and a thread pool.
- Higher-order foot (a second-order characteristic) and a less diffusive
  interpolation (quadratic over the point lattice) are possible upgrades.
