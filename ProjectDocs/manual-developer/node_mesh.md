# node_mesh (and node_convection_apply, bounda_time_until_value)

## Implementation (C163, 2026-12-08)

- `database.cc`: `data_length[NODE_MESH] = ndim` (was 1).
- `general.cc` `node_options_mesh( inod, options_mesh, node_mesh )`
  (declared in tochnog.h): the global `options_mesh` overruled by the
  node's `NODE_MESH`; other words than `-follow_material` /
  `-fixed_in_space` give `db_error( NODE_MESH, inod )`.
- `locate.cc` `locate()`: the per-node switch decides the node motion.
- `general.cc` `general()`: per element, `node_mesh_all[MNOL*MDIM]` and
  `node_convection_off[MNOL]` (from `NODE_CONVECTION_APPLY -no`, only when
  `convection_apply_switch()` is not `-no`) are computed once; the
  `lagrange` / `lagrange_flow` decisions of row node `inol` use them.
- `check.cc` `check_bounda_time_until_value()` (called from input.cc after
  the other input checks): error when any `BOUNDA_TIME_UNTIL_VALUE` record
  exists (see [bounda_time_until_data](bounda_time_until_data.md)).

## Verification

Professional 02-08-2026 probes (scratch c163):
- node_convection_apply 2 / 2+3 -no, 1D condif bar: equal to 1e-6.
- node_mesh: node coordinates equal (1D, 2D per dimension); the 1-word
  record in 2D is an error in both. Temperatures with a mixed element
  differ by about 3 % (see the user manual).
- Note: on a one-step run the Professional applies no convection at all
  (it seems to convect with the velocity of the previous step); the GNU
  convects with the new velocity. Pre-existing, not part of C163
  (BACKLOG C212; a preloaded velocity does not change it).
- Mixed-element convection (class A C163-NODE-MESH-MIXED, 2026-12-20):
  `general.cc` sets `lagrange` per row (`row_mesh[jdim]`). Scratch
  variants of the convective velocity (standard ALE `v - sum h_k
  v_mesh,k`, element Lagrangian if any node follows, full Eulerian,
  per-row mixes) all differ from the Professional; the rule is kept.

Tests: `node_convection_apply1`, `node_mesh1`, `node_mesh_error1`,
`bounda_time_until_value_error1`.

## Pending

- `beam.cc`, `truss.cc`, `spring.cc`, `conspr.cc`, `contact.cc` read only
  `OPTIONS_MESH`.
