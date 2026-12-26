# mesh_activate_gravity_time

## Implementación

- **Función**: `mesh_activate_gravity_factor()` in `mesh.cc`. Returns the
  gravity activation factor (0 before activation, 1 after, interpolated) for
  an element. Called from `materi.cc` after `force_gravity_calculate()`, the
  gravity vector is multiplied by the factor.
- **Keywords** (data_class CONTROL, index 0) in `database.cc`:
  `mesh_activate_gravity_time` (DOUBLE 2), `_element`/`_element_group`
  (INTEGER variable), `_geometry` (INTEGER 2), `_method` (INTEGER 1),
  `_stiffness_factor` (DOUBLE 1), `_time_initial` (DOUBLE 1),
  `_time_strain_settlement` (INTEGER 1), and `control_mesh_activate_gravity_apply`
  (INTEGER variable). Enums in `tochnog.h`.
- **Selección de elementos**: `_element` (range match), `_element_group`
  (group match), `_geometry` (all nodes inside). Without a selection record,
  all elements apply.
- **Interpolación**: the element activation interval is `time_start`..`time_end`
  (the manual interpolates by the lowest/highest element coordinate; here the
  full window is used for a single element — bottom-to-top interpolation is a
  simplification).
- **`_time_initial`**: before `time_of_birth` the factor is 0.

## Pendiente

- Nada pendiente del `mesh_activate_gravity_*`: method 1 y 2 implementados.
  Nota: con stiffness_factor bajo y dofs libres el modelo puede ser
  numéricamente inestable (documentado en el test mesh_act_grav2, que usa
  todos los nodos fijos).

## F4 T8 (2026-10-10, BACKLOG C46d)

- `mesh.cc` `mesh_activate_gravity_factor()` rewritten with three static
  helpers: `mesh_activate_gravity_selected(index, ...)` (selection
  records of one index; none = all), `mesh_activate_gravity_vertical()`
  (the last coordinate: x in 1D, y in 2D, z in 3D, from `NODE_START_REFINED`;
  1D read index 1 before C231, 2026-12-26), and
  `mesh_activate_gravity_range(index, zmin, zmax)` (vertical range of the
  selected elements, cached per index and per (time_current, dtime,
  max element)). The first index whose selection contains the element
  wins. Element window: `t_start_el = ts + (te-ts)(zmin_el-zmin)/(zmax-zmin)`,
  `t_end_el` with `zmax_el`. Time `time_current + dtime` (end of step;
  the start of step was worse against the Professional).
- Default method `-METHOD2` (manual 6.810; before `-METHOD1`). Before the
  element start time: factor 0, stiffness factor `stiff_factor_val`
  (default 1e-6); the old code gave a method-2 element full gravity on
  the reduced stiffness. Between start and end: factor ramps, stiffness 1
  (manual text; a stiffness ramp matched `vely` above the front but made
  `veliy` 9 % worse).
- `materi.cc` `materi()`: the stiffness factor now scales the material
  tangent `ddsdde` and the stress increment right after `set_stress()`
  (a material with the reduced stiffness). The old post-hoc scaling of
  the whole `element_matrix` / `element_lhside` left the internal force
  and the stress-projection rows unscaled: Newton updates 1e6 too large
  (Bi-CG divergence) or full-stiffness stresses stored in the soft
  elements (sigyy 349 at the top of `mesh_activate1`).

## Hardcoded parameters (F4 T8)

- Stiffness factor default 1e-6 (manual). Activation by element extreme
  vertical coordinates (not per integration point).

## C46d (2026-11-26): -method1 takes the element out of the calculation

- `mesh.cc` `mesh_activate_gravity_method1_any()` (any active index with
  `-method1`) and `mesh_activate_gravity_in_calculation(element, group,
  time)`: 0 for a `-method1` element up to its `_time_initial` and up to
  its start time of activation (same window as the gravity factor). Since
  2026-12-06 (METHOD1-VELI-ACTIVATION) the comparison is strict without a
  tolerance, `time > t_start_el`, as the Professional; the former 1e-10
  tolerance kept an element whose start time round-off places just before
  the end of the step out one step too long (one missing `veliy`
  increment). Probes (scratch mva, three quad4, hand-written exact
  coordinates, dt 0.01 / 0.05 / 0.1 / 0.25): all = Professional.
- `elem.cc` `elem()` returns early for such an element (like a
  `group_time` element that is not alive); `bounda.cc`
  `bounda_node_dormant()` counts it as not alive, so nodes without any
  element in the calculation are dormant (not driven by `bounda_dof`,
  zeroed by `node_dof_empty_apply()` except the displacement).
- Professional 02-08-2026 probes (`mesh_activate_gravity_time1` column
  with `-method1`, end times 0.05 .. 0.5): node velocities, integration
  point stresses and reactions equal; nodal stresses equal without
  `materi_strain_total`. Test `mesh_activate_gravity_method1`.
- The old partly-activated-element residual is gone (column = Professional
  to 3e-12 in node_dof; closed by later work after F4 T8, not bisected).
- Residuals (class B): METHOD1-VELI-ACTIVATION closed 2026-12-06 (strict
  start-time comparison above); METHOD1-MACRO-ROUNDING closed
  2026-12-06 (the `control_mesh_macro` coordinates are the lower corner
  plus i times the spacing, rounded as the Professional, see
  dev/control_mesh_macro);
  STRAIN-RECOVERY-BIRTH closed 2026-12-06 (= Professional: the strain
  blocks take the absolute form of the stress at a birth or a death, see
  dev/group_time). STRESS-RECOVERY-BIRTH closed 2026-12-06 (= Professional):
  with the incremental nodal stress recovery (`general.cc`
  `stress_recovery_absolute = !materi_strain_total`) an element entering
  the calculation in the step (`group.cc` `element_recovery_birth()`:
  out at `time_current`, in at `time_current + dtime`, by `group_time` /
  `group_time_fill` or `-method1`) has past nodal stress 0 in the lumped
  term of `general.cc` and assembles `volume w new_sig / dtime` in
  `materi.cc` instead of the increment. The shared node then ends at
  `sum(w sig_new) / sum(w)`, the absolute average, when its old value was
  the average of the older elements. Tests
  `mesh_activate_gravity_method1_strain_total1`,
  `group_time_stress_recovery1` (= Professional, RED on the base).
  STRESS-RECOVERY-INCREMENTAL closed 2026-12-06: absolute recovery in
  every case (dev/nodal_stress_recovery).

## Pending refactorings (F4 T8)

- Per-integration-point activation is no longer needed (C46d closed);
  `materi.cc` `strain_settlement` code still reads
  `MESH_ACTIVATE_GRAVITY_TIME` index 0 only.

