# post_global_summed (developer)

## Where

- `tochnog.h`: enums `POST_NODE_SUMMED`, `POST_ELEMENT_SUMMED`,
  `POST_GROUP_SUMMED`, `POST_ELEMENT_VOLUME_SUMMED`,
  `POST_ELEMENT_MASS_SUMMED`, `POST_FORCE_GRAVITY_SUMMED`,
  `POST_NODE_DOF_SUMMED`, appended before `LAST_DUMMY` (the `.dbs` stores
  raw enum values).
- `database.cc`: records with `data_class POST`, `no_index 1`; INTEGER
  for the counts; `post_group_summed` and `post_node_dof_summed` have a
  variable length (`DATA_ITEM_SIZE`, `fixed_length 0`).
- `post.cc`, `post_global_summed()`: called from the `post_count` /
  `post_data` block after `post_group_volume_summed`. Each record is
  computed only when `post_item_requested()` sees it in a `target_item`
  or `control_print` (C162, 2026-12-09).

## Implementation details

- Elements: active `ELEMENT` records whose `element_empty` is `-no` or
  `-front` (same filter as `post_group_volume_summed`); group from
  `ELEMENT_GROUP` (default 0), volume from `ELEMENT_VOLUME`, density from
  `GROUP_MATERI_DENSITY` (default 0).
- Gravity: `force_gravity_calculate()` (current factor of
  `force_gravity_time`, `options_skip_gravity`) times the total mass.
- Nodes: active `NODE` records; `NODE_DOF` summed over the first
  `nuknwn` entries.
- Verified against the Professional 02-08-2026 (probe c162, test
  `post_global_summed1`): every value equal, `post_node_dof_summed`
  over all 10 dofs to 1e-12 relative.

## Pending

- Per-node `node_inertia` for the material mass (the Professional fills
  it at every node; DIVERGENCES C162-NODE-INERTIA, class B).

## post_materi_inertia_summed (2026-12-09)

- Enum `POST_MATERI_INERTIA_SUMMED` (end of the list), `database.cc`
  DOUBLE_PRECISION, MDIM, variable length, no index, class POST.
- `elem.cc` (serial part of the assembly, before
  `parallel_sys_routine( &parallel_element_loop )`): globals
  `inertia_summed_on` (= `materi_velocity` and
  `post_item_requested`) and `inertia_summed_acc[MDIM]`, zeroed before
  every assembly; after the loop the ndim values are PUT, so the last
  assembly of the step (the converged one) is kept.
- `general.cc`, lumped inertia term: for a `MATERI_VELOCITY` dof the
  element share `volume*tmp` (tmp = weight * density * (v_new - v_old) /
  dtime, the same term assembled into the right-hand side, HRZ / tria6
  weights included) is subtracted from `inertia_summed_acc[direction]`
  under `parallel_sys_lock()` (thread safe). Sign = Professional (probe
  c162i: -8.1436e-3 for a downward acceleration).

## post_bounda_force_summed (2026-12-09)

`bounda.cc`, `bounda()`: when `post_item_requested(
POST_BOUNDA_FORCE_SUMMED )` (made non-static in `post.cc`), a per-node
array of `npuknwn` values records the `bounda_force` load written to
`NODE_RHSIDE` (the last record wins, sine loads included). At
`end_of_bounda` the values are summed over the nodes and stored for the
principal dofs only (`DOF_PRINCIPAL` != -no), the length the
Professional prints. No `node_bounda_force` record is created, so the
`.dbs` of other models does not change (the Professional prints one at
every node). Test `post_bounda_force_summed1` (= Professional `5 3`).
- `post_group_summed` differs from the Professional on small models
  (class D C162-GROUP-SUMMED); the Professional count is not explained.
- The Professional also prints `post_node_dof_average` / `_maximum` /
  `_minimum`, `post_node_rhside_fixed` / `_free` and
  `post_solver_diagonal_*` in every `.dbs`; not part of this unit.
