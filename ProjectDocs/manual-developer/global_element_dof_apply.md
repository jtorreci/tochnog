# global_element_dof_apply — developer

- `db_number()` alias (`database.cc`) of `OPTIONS_ELEMENT_DOF` (INTEGER,
  `no_index`), global `options_element_dof` (initia.cc, default `-YES`).
- New switch word `-only` (enum `ONLY`, after `LAMBDA`). `top()`
  (`top.cc`) turns `-ONLY` into `element_dof_only = 1` (initia.cc) and
  `options_element_dof = -YES`, so every `options_element_dof==-YES`
  consumer keeps storing `ELEMENT_INTPNT_DOF`.
- `element_dof_only` skips the node update of non-principal dofs in
  `parallel_new_dof_diagonal()` (`dof.cc`; the displacement is still
  integrated from the velocity afterwards) and the hoisted post-solve
  nodal stress assignment in `top()`.
- Not changed: the derivative averaging of `element_loop()` (`elem.cc`).

## Pending

- BACKLOG C144: plastic `-no` nodal state differs from the Professional.

## C93 (2026-11-27)

- With `-no` and `post_element_force` records, `element_loop()` (`elem.cc`)
  allocates `materi_ip_stress` / `materi_ip_stress_npoint` (`polynom.cc`):
  6 stress components per point of each element, `stress_indx()` order.
  `elem()` fills each point from the interpolated unknowns and `materi()`
  overwrites it with the constitutive stress, at the same place and with the
  same gates as the `ELEMENT_INTPNT_DOF` write of `-yes` (not in
  `find_local_softvar` or `stress_recovery_post_pass`). Each element owns
  its slots, so the threads never share one; the store is allocated before
  the threads start.
- `pef_intpnt_dof()` (`calcul_force.cc`) returns `ELEMENT_INTPNT_DOF` with
  `-yes` or the store in the same layout with `-no`; every section path
  (1D, the tensor helpers, `pol()`) reads it.
- `ELEMENT_INTPNT_DOF` itself is not written with `-no` (58 readers).
- C136 (2026-11-29, class A C136-GEDA-NO-NODAL): with `-no` each step
  starts from the nodal stresses interpolated to the integration points
  (`elem.cc`, `new_unknowns` from `h * new_dof`); the nodal values are the
  `-yes` output recovery. The Professional projects with
  sum(N w sigma) / sum(N w) instead (lumped). The drift with the steps is
  inherent to the mode; not aligned. `control_mesh_map` with `-yes`
  re-initialises the new integration points from the nodes once per map
  (`mesh_map.cc`, `ELEMENT_DOF_INITIALISED` 0). Guard
  `global_element_dof_apply_steps1`.
