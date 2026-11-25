# control_print_dof

## Implementación

- **Output**: `print_dof()` in `print_hi.cc` (same file as
  `print_history` / `print_history_smooth`). Invoked from the control loop
  in `top.cc`:
  ```
  if ( db_active_index( CONTROL_PRINT_DOF, icontrol, VERSION_NORMAL ) ) {
    db( CONTROL_PRINT_DOF, icontrol, ival, ddum, ldum, VERSION_NORMAL, GET );
    if ( ival[0]!=-NO ) print_dof( icontrol, ival[0] );
  }
  ```
- **Keyword**: `control_print_dof` (data_class CONTROL, data_length 1,
  type INTEGER) registered in `database.cc`. `ival[0]` holds the switch.
- **New enum**: `CONTROL_PRINT_DOF` in `tochnog.h` / `tochnog-mod.h`
  (kept in sync).
- **Layout**: for each time step (each call appends), for each dof
  component (in `node_dof` order via `dof_scal_vec_mat`), for each node,
  write `x y z <value>`. Matrices (stress) use `stress_indx(kk,ll)` to map
  the 6 Voigt components xx,yy,zz,xy,xz,yz. The loop runs over the
  PRIMARY unknowns (`ipuknwn < nuknwn/nder`, step `nval`, type from
  `dof_scal_vec_mat[ipuknwn*nder]`), see
  [print_dof_component_loop](print_dof_component_loop.md) (C23 fix).

## Diseño / decisiones

- `db_version_copy(VERSION_NORMAL, VERSION_PRINT)` +
  `renumbering(VERSION_PRINT, NO, 0, 0, ...)` before reading `NODE_DOF`
  (same as print_vtk).
- Layout of the Professional 02-08-2026 (BACKLOG C26, owner decision
  2026-11-25): one file per dof component `<dof>.<suffix>` (name from
  `db_name(dof_label[indx])`) and one per direction `coord_<idim>.<suffix>`,
  all written by the local lambda `write_file` with `fopen(..., "w")`, so
  every print rewrites them. Suffix: the control index for
  `-separate_index` / `-yes`, the static print counter for
  `-separate_sequential` (shared by the dof and coordinate files; before,
  the coordinate file of `-separate_sequential` was always `coord.0`).
- Line format `%.12e ` per coordinate, then `%.12e %ld\n` (value, node)
  with `control_print_dof_id -yes` or `%.12e \n` (trailing space, as the
  Professional) with `-no`.

## Detalles

- Dof detection uses `dof_label` + `dof_scal_vec_mat`
  (`-SCALAR`/`-VECTOR`/`-MATRIX`), same as `print_vt` / `print_tb`.
- Only the dof values are written, not their derivatives (one file per
  primary unknown component). The time is NOT written; use
  `-separate_sequential` for a series (one file set per print).

## Pendiente

- `control_print_dof_id` is implemented (node number column; default
  `-yes`, see [control_print_dof_id](control_print_dof_id.md)).
  `_smooth_dof`, `_smooth_n` and `_line` variants are not implemented.
- No time column: the print sequence number of `-separate_sequential`
  must be correlated with the step sequence.
- `-separate_sequential` numbering uses a static counter (resets per run).

## Differences with the Professional version

- **`control_print_dof` file layout** (BACKLOG C26, closed 2026-11-25 by
  following the Professional): one file per dof and per coordinate
  direction, `%.12e`, rewritten per print; byte-equal to the Professional
  02-08-2026 (`test-2026/control_print_dof_files1`). The
  `control_print_dof_id` default still differs (row DOF-ID-DEFAULT).
  Index: [DIVERGENCES-PROFESSIONAL.md](../DIVERGENCES-PROFESSIONAL.md).
