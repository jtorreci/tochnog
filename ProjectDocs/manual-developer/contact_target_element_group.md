# contact_target_element_group: generated node_boundary (developer)

## Where

- `area.cc`, `void mesh_boundary_set( void )` (renamed from
  `contact_node_boundary_set` in F5 T2 V3, see `mesh_boundary.md`; after
  `element_normal_set`): generates `NODE_BOUNDARY` (`-yes`) for the nodes
  of the element sides that no other side-bearing element shares. Runs
  only when `CONTACT_TARGET_ELEMENT_GROUP 0` is active and no
  `NODE_BOUNDARY` record exists.
- `top.cc`, `iteration_start()`: calls it after `element_normal_set()`,
  i.e. serially before `element_loop()` and `parallel_contact()` (db
  allocation is not allowed in the parallel loops).
- Prototype in `tochnog.h` / `tochnog-mod.h`.
- Consumer: `contact.cc` `parallel_contact()`: element targets are looped
  only when `db_max_index(NODE_BOUNDARY) >= 0`, and a target side is used
  when `number_of_side_boundary_nodes==ndim`.

## Implementation details

- Side tables: the static `element_normal_sides()` of area.cc (1D bar2;
  2D tria3/tria6/quad4/quad9/quad16; 3D tet4/hex8/hex27). Node ->
  element compressed lists and the "another element holds all side
  nodes" test are the same as in `element_normal_set()`.
- Elements of other types (truss, beam, spring, interface, ...) are
  ignored: they neither define nor hide boundary sides.
- `mesh_has_changed()` deletes NODE-class records (node_boundary
  included); the next `iteration_start()` regenerates the boundary for
  the new mesh.
- Hand-written `node_boundary` (GNU 2014 inputs) disables the generation,
  so those inputs keep their meaning (sfnet `contac1`, `contac4`).

## Verification

- Professional 02-08-2026 node_boundary sets are equal: `contac1` nodes
  1, 2, 3, 5 (interior node 4 excluded); 2D 3 x 2 quad4 block, all nodes
  except the two interior ones.
- `contac1` velx 0.02/0.01 = Pro (before 0.03/0); `contac4` temperatures
  1.5 and dofs = Pro exactly; `axisym3` velx -9.99981e-4 (Pro -9.99981e-4).
- Tests `contact_element_target_boundary1` (1D) and
  `contact_element_target_boundary2d1` (2D quad4): RED rc 1 old / GREEN
  rc 0 new; the Professional meets both targets.

## Fixed-mesh prediction (C173, 2026-12-08)

- `contact.cc`, `parallel_contact()`: `contact_predict[idim]` (iteration 1,
  or `-fixed_in_space` direction without `materi_displacement`) adds
  `vel*dtime` to `cont_coord`, `tar_coord` and `tar_side_coord`. Before,
  only iteration 1 predicted: on a fixed mesh the contact of iteration 1
  was lost in iteration 2, whose solve overwrote it (trace: 3 CONTACT
  calls per step, only the first with `cont_inod`).
- Verification: `contact_element_target_fixed_mesh1` (3 iterations):
  node 7 vely -19.3295, node 10 -95.0951 = Professional 02-08-2026
  (-19.32953 / -95.09508); with 1 iteration -19.0509 / -94.9851 =
  Professional; RED on the B1 binary (vely -100). The 7 sfnet contact
  inputs give byte-identical .dbs before/after.

## C40 residuals (resolved 2026-11-26)

- `parallel_contact` (`contact.cc`): once `point_el` puts the contacter
  inside a target element, the element is rejected with the Professional
  error "Error, a target element has all nodes on the boundary of the
  mesh." (`pri` + `exit_tn_on_error`, which takes the parallel lock
  itself) when every node is in `node_boundary`.
- The side test compares the boundary nodes of the side with
  `nnol_side` (was `ndim`, which rejected every 4-node hex8 side).
- hex8 nodes are in tensor order; the face lists are cyclic
  (`{0,1,3,2}`, `{0,1,5,4}`, `{1,3,7,5}`, `{3,2,6,7}`, `{2,0,4,6}`,
  `{4,5,7,6}`), as `project_point_exactly_on_quad` expects.
- `project.cc` `project_point_exactly_on_quad`: `weight[i]` now belongs
  to `coord<i>` (weights 2 and 3 were swapped). Its only caller is
  `contact.cc`. The `weight` buffer holds `MNOL` values (was `MDIM`, a
  heap overflow on a hex8 side).
- Measured with Professional 02-08-2026 probes: single-layer quad4 and
  hex8 targets stop, a single layer without penetration runs; hex8 top,
  bottom and y faces equal to 1e-7 (two contacter nodes at different
  speeds); the x faces give no contact in the Professional (class D
  HEX8-TARGET-X-FACE).

## Differences with the Professional version

- **HEX8-TARGET-X-FACE** (class D). The Professional finds no contact
  on the x faces of a hex8 target; the GNU handles all six faces alike.
- **CONTACT-TARGET-REQUIRED** (class C, GNU extension, owner decision
  2026-12-06). Without a target record the Professional stops; the GNU
  accepts it (2014 inputs `contact`, `contact_block`, `contact_heatgen`,
  `contact_ctrl_apply`). No code change: the missing-target path stays.
- `node_boundary` / `element_boundary` written in every run by the
  Professional: class A MESH-BOUNDARY-DEFAULT and class D
  ELEMENT-BOUNDARY-ALL. Index:
  [DIVERGENCES-PROFESSIONAL.md](../DIVERGENCES-PROFESSIONAL.md).
