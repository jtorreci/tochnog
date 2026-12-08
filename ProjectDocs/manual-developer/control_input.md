# control_input — developer

- Record `CONTROL_INPUT` (INTEGER, length 1, class CONTROL; `database.cc`
  before `control_materi_dynamic`, enum before
  `CONTROL_MATERI_DAMAGE_APPLY`).
- `input_control_input( icontrol )` (`input.cc`), called by `top()`
  (`top.cc`) at the entry of every control index, right after `ICONTROL`
  is set. Opens `<icontrol>.dat` in the working directory (missing:
  return).
- `input_simple_records( in, strict, mesh_read )` (`input.cc`, static):
  the simple record reader factored out of `input_runtime()` (no comments,
  defines, arithmetic or ranges). `strict` 0 keeps the runtime-file
  behaviour byte-identical (silent stop at the first bad word, `in >>
  index`, `any_runtime`); `strict` 1 (control_input) calls `check()` on
  each record, requires an integer index and stops with `Error for
  control_input detected.` / `Error detected near: <word>`.
- When a `node` or `element` record was read: zero `node_dof`,
  `node_start_refined` / `node_dof_start_refined` for the new nodes,
  zero `element_dof` and `nonlocal_element_info` for the new elements
  (the initialization of `top()`), and `element_dof_initialised` 1 when
  `options_element_dof -yes` (the default), so `elem.cc` reads the zero
  `element_intpnt_dof` instead of interpolating the node values: a new
  element starts stress-free, as the Professional 02-08-2026 (C96,
  2026-12-08; with `-no` it stays 0). The same elements are registered
  with `element_recovery_birth_control_input()` (group.cc, a per-element
  table of the time they were added): `element_recovery_birth()` returns
  1 in the step that starts at that time, so the incremental nodal
  recovery of the strain tensors takes the absolute form
  (STRAIN-RECOVERY-BIRTH) and the shared nodes get the average of the
  current point strains (eptyy -0.01 in `control_input_newelem1`, as the
  Professional). The table is not stored in the `.dbs`; then
  `mesh_has_changed( VERSION_NORMAL )`.
- Pending: `max_control` is computed before the loop, so a control record
  the file adds at a higher index than any other control record is not
  visited.

## Differences with the Professional version

None known for the new-element state (C96 closed = Professional,
2026-12-08); see the user page for the `end_data` remark.
