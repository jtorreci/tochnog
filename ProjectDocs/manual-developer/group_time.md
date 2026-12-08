# group_time

## Implementation

- `group.cc` `group_time_alive(element_group, time_total)`: the single
  activity test of a `group_time` record: active when there is no record,
  when `time_total == 0 && birth == 0`, or when
  `birth < time_total <= death`. Declared in `tochnog.h` /
  `tochnog-mod.h`.
- `elem.cc` `elem()`: returns early (no element contribution) when the
  group has a `group_time` record and `group_time_alive()` is false. Same
  test as before 2026-10-06, now through the helper.
- `bounda.cc` `bounda_node_dormant(max_node, time_total)` (static,
  C39 2026-10-06): when at least one `group_time` record exists, loops
  over the active elements, marks the nodes of elements whose group is
  alive and returns an array `[0..max_node]` with 1 for a node that has
  elements but none alive ("dormant"). Returns NULL without `group_time`
  records, so models without the record run exactly the old code.
  `bounda()` skips the dormant nodes for the prescribed-dof branch
  (`bounda_dof` / `bounda_unknown`, the `unknown` flag): `NODE_BOUNDED`
  stays 0 and `NODE_DOF` new is not overwritten. `bounda_force` records
  are not affected. The array is freed next to `nodes_in_geometry`.

## Verification

- Professional 02-08-2026, test `other/truss8` (truss born at t = 1,
  node 1 velx 0.1 from t = 0): Pro node 1 disx 0 at t = 0.5/1, 0.05 at
  1.5, 0.1 at 2; GNU before 0.05/0.1/0.15/0.2, after = Pro at every step
  (node 2 = Pro before and after).
- Own test `validation-suite/test-2026/group_time_bounda_dormant1`
  (registered `run_ok` in `scripts/build_safe.sh`): adds a second truss
  without `group_time` whose bounded node keeps moving (disx 0.2). RED on
  the old binary (rc 1), GREEN after (rc 0); the Professional passes it.
- Corpus: only `other/truss8` and the new test contain `group_time`.

## Hardcoded data / pending

- `group_time` and `mesh_activate_gravity_method -method1` (C46d) make an
  element inactive here; elements removed by `control_mesh_delete*` are
  not considered dormant (not measured on the Professional).
- C39-DEATH (2026-11-26, Professional 02-08-2026, probes c39): with the
  default `global_node_dof_empty -yes` the dormant nodes are not driven
  and `node_dof_empty_apply()` zeroes their velocity (free nodes of a
  dead group included; the old "keeps its velocity" note predates
  `global_node_dof_empty`). With `-no` the Professional still applies the
  `bounda_dof` of the inactive nodes (death, birth and `-method1`), so
  `bounda_node_dormant()` (non-empty_type call) then marks only the nodes
  excluded by `(control_)mesh_element_group_apply`. Tests
  `group_time_empty_no_bounda1/2`, `mesh_activate_gravity_method1_empty_no1`.
- Nodes without any element are not marked dormant (the Professional
  aborts such a model with a singular-matrix message).

## Nodal stress at birth (STRESS-RECOVERY-BIRTH, 2026-12-06)

- `group.cc` `element_recovery_birth( element, element_group )`: 1 when
  the element is out of the calculation at `time_current` and in it at
  `time_current + dtime` (`group_time_alive`, also `group_time_fill`;
  `mesh_activate_gravity_in_calculation` for `-method1`).
- Unreachable since STRESS-RECOVERY-INCREMENTAL (2026-12-06,
  `stress_recovery_absolute = 1` always; pending removal together with
  `node_recovery_death()`). Was used only with the incremental nodal stress recovery
  (`stress_recovery_absolute==0`, i.e. `materi_strain_total`): `general.cc`
  takes past nodal stress 0 for such an element and `materi.cc` assembles
  `volume w new_sig / dtime`, so the element enters with the absolute
  form. Evaluated once per `general()` / `materi()` call.
- Differential on the 532 suite inputs with `materi_strain_total`:
  identical (none has a birth with a shared node).

## Nodal stress at death (STRESS-RECOVERY-INCREMENTAL deaths, 2026-12-06)

- `group.cc` `node_recovery_death( inod )`: 1 when an element of the node
  (`NODE_ELEMENT`) is in the calculation at `time_current` and out of it at
  `time_current + dtime` (`group_time` / `group_time_fill`). Returns 0 at
  once when neither record exists.
- The old nodal stress of such a node still holds the dead element's
  weight. In the death step every surviving element assembles that node
  with the absolute form (`general.cc` past nodal stress 0, `materi.cc`
  `volume w new_sig / dtime`); the choice is per (element, node), so the
  other nodes of the surviving elements stay incremental and consistent.
- Evaluated per node and integration point (one `NODE_ELEMENT` scan); only
  models with `group_time` / `group_time_fill` pay for it.
- Probes on the Professional 02-08-2026 (scratch sri): stacked pair, the
  upper quad4 dead after t 1, middle node -0.5 (GNU before 0); three
  quad4 with the upper one dead, nodes 4 / 5 = Professional to 1e-12.
  Updated geometry (`-updated`, `-updated_linear`, two quad4 with
  different stiffness): the incremental recovery already = Professional.
- Differential on the 12 suite inputs with `group_time` /
  `group_time_fill`: only the two new tests change.

## Nodal strains at birth and death (STRAIN-RECOVERY-BIRTH, 2026-12-06)

- The strain tensors are always recovered incrementally
  (`materi.cc` strain block, `strain_recovery_weight`). At a birth
  (`element_recovery_birth`) or at a node of a death
  (`node_recovery_death`) they take the absolute form of the stress:
  `general.cc` takes past nodal value 0 for `MATERI_STRAIN_TOTAL`,
  `_ELASTI`, `_PLASTI` and the ten per-model plastic strains, and
  `materi.cc` assembles `volume w (old + inc) / dtime`.
- `old_ept`, `old_epe`, `old_epp` are integration-point states
  (`ELEMENT_INTPNT_DOF`, elem.cc). The per-model plastic strains have no
  integration-point state (their `old_unknowns` is the nodal
  interpolation, which the least-squares weight maps back to the nodal
  value, so using it would change nothing): a born element takes 0, a
  surviving one `old_epp` when `materi_strain_plasti` is present (equal to
  the per-model strain in a group with that model), else the nodal
  interpolation (residual, no probe).
- `materi.cc` evaluates `element_recovery_birth()` once per call
  (`strain_recovery_birth`), independent of `stress_recovery_absolute`.
- Probes on the Professional 02-08-2026 (scratch stb): birth and death
  pairs with `materi_strain_total` + `_elasti` + `_plasti` = Professional;
  von Mises birth: `eppyy` = `eppvoyy` at the birth node (the plastic
  solution itself differs from the Professional).
- Differential on the 18 suite inputs with `group_time` / `-method1`: the
  four with `materi_strain_total` and a birth or death change, their
  strains now = Professional to 1e-9.

## Differences with the Professional version

None known for the nodes of inactive elements (C39-DEATH closed
2026-11-26).
