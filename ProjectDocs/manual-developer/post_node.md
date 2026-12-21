# post_node (developer)

## Where implemented

- `database.cc`: `POST_NODE`, INTEGER, `data_length` `DATA_ITEM_SIZE`
  (was 4 until C175, 2026-12-08: a `-ra ... -ra` range did not fit).
- `post.cc` `post()`: loop over the `post_node` records; for a range
  (`post_node[2]==-RA`) the nodes are expanded once with `range_expand()`
  (so `mrange` applies, C95) into the static marker array
  `post_node_in_range` (size max_node+2), freed after the parallel loop.
- `post.cc` `parallel_post_node()`: node selection: a node number
  (`post_node[2]>0`), `-RA` (marker array), `-ALL`, else a geometry entity
  through `geometry()`.
- Globals `post_node[DATA_ITEM_SIZE]`, `post_node_length`, `npost_node`
  (`tochnog.h`, `initia.cc`).

- `-node_rhside -moment` (C213, 2026-12-21): `node_rhside` holds one
  value per principal unknown (`npuknwn`), so the force components are
  read at `vel_indx/nder + k` (as in `area.cc`), not at the node_dof
  offset `vel_indx + k*nder` (wrong slots with `derivatives`). `post()`
  refuses `-moment` without `materi_velocity` before the parallel loop
  (`vel_indx` is -1 then).

## Verification

Professional 02-08-2026 (scratch "c175", 1D bar): 12 forms (range
`-from 2 -to 2`, `-ra 1 2 -ra`, `-from 1 -to 2`, `-all`, node 2,
`-geometry_point 0`, each with `-sum` and `-average`) equal. Test
`post_node_range1`.

C213 tests: `post_node_moment_derivatives1` (moment of the right edge
equal with and without derivatives, 2.29166666667),
`post_node_moment_no_velocity_error1` (condif model, input error).

## Pending

- C220 (decided 2026-12-21, class D): the GNU keeps the manual moment
  around the origin; a moment around a given point or node would need
  new syntax and is not planned (M_P = M_O - r_P x R covers it).

- A node number 0 (`post_node[2]>0` test) falls through to the geometry
  branch; not probed.
