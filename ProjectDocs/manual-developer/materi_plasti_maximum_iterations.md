# materi_plasti_maximum_iterations

## Files and functions

- `database.cc`: two records, registered next to each other.
  - `GROUP_MATERI_PLASTI_MAXIMUM_ITERATIONS` (GNU, per group): INTEGER,
    length 1, class MATERI, requires `GROUP_TYPE`.
  - `MATERI_PLASTI_MAXIMUM_ITERATIONS` (F5 T3 B, manual Professional
    6.804): INTEGER, length 1, class MATERI, `no_index`.
- The enum `MATERI_PLASTI_MAXIMUM_ITERATIONS` is appended in `tochnog.h` /
  `tochnog-mod.h` (F5 T3 B block).
- `stress.cc`, routine `stress()`: the block that sets `max_plasti_iter`.

## Implementation details

- Defaults: `materi_plasti_f_nonlocal && viscoplasti` → 2,
  `viscoplasti` → 30 (C183; 10 before), otherwise `MAX_PLASTI_ITER` (20000, manual 6.804,
  owner 2026-11-06, BACKLOG C112; `MAX_ITER` 1000 before). `MAX_ITER`
  (1000) still bounds the membrane plane-stress loop.
- Override: `db( GROUP_MATERI_PLASTI_MAXIMUM_ITERATIONS, gr, ...,
  GET_IF_EXISTS ) || db( MATERI_PLASTI_MAXIMUM_ITERATIONS, 0, ...,
  GET_IF_EXISTS )`, so the group record wins over the global one. A value
  below 1 prints an error naming both records and exits.
- Loop guard: `while ( !plasti_found && total_plasti_iter<max_plasti_iter )`.
  Reaching the cap is reported at the end of the run (C187, below).

## Unconverged points (C187, 2026-12-14)

- `stress.cc` `set_stress()`, after the loop: `!plasti_found` adds the point
  to the static counter `plasti_uncon_pass` (under `parallel_sys_lock()`),
  except `materi_plasti_f_nonlocal && viscoplasti` and the incremental laws
  (`plasti_incremental`: `plasti_incr()` does not use the loop). The lowest
  element number of the step is kept (independent of the thread order).
- `plasti_unconverged_pass_start()` resets the counter at the start of every
  `element_loop()` (elem.cc), so only the last loop of a step remains: the
  post-solve material pass, i.e. the stored state.
- `plasti_unconverged_step_end( time_current )` (top.cc, after that pass) adds
  the step to the totals; `plasti_unconverged_report()` prints them with
  `pri()` at the start of `exit_tn()` (miscel.cc).

## Yield tolerance (C187, 2026-12-14)

- `plasti_f_tolerance( plasti_type, sig )` (stress.cc): `EPS_F` 1e-6, with the
  floor `EPS_F_RELATIVE` 1e-9 times `array_size( sig )` for the laws whose f
  is a stress computed with `matrix_eigenvalues()`. The round-off of f was
  ~1e-10 of the stress in sfnet `examp16`; with stresses of 3e5 (Pa) f could
  not stay below 1e-6. The restarted return
  (`surface_restart`) then used up the whole cap and kept the iterate where
  it ended: f up to 17 % of the stress in sfnet `examp16`.
- Not for `vonmises`, `druckprag`, `cap` (stress invariants, round-off far
  below `EPS_F`; a floor moved `control_repeat_first_step_velocity1` by 5e-9
  off the Professional), nor for laws whose f is a strain, dimensionless or a
  power of the stress (`hardsoil`, `gurson`, `hlc`, `diprisco`, `camclay`,
  `gencam_bonded`, `cap1`, `matsuokanakai`), nor for `user`. Their tolerance
  stays absolute; they are listed in `plasti_absolute_laws[]`.
- Groups with several laws: `plasti_rule()` with `-NONE` returns the law with
  the largest f. The lambda `govern_yield_check` (first iteration and final
  check) tests the laws of `plasti_absolute_laws[]` one by one when that f is
  between `EPS_F` and the stress tolerance; a violated one becomes the
  governing law. Without it hardsoil next to `compression` in Pa was 1.6 %
  off without a warning (`plasti_tolerance_multi_law1`).
- A new yield law must be added to `plasti_f_tolerance` or to
  `plasti_absolute_laws[]`.
- The floor acts above a stress size of 1e3; below it nothing changes.

## Verification

Professional 02-08-2026 probes on the `plasti_apply1` square without
`plasti_apply -no`: default sigyy -3.39353 (GNU equal), cap 1 -21.9773
(GNU -21.978), cap 0 accepted as 1. Suite: `materi_plasti_maximum_iterations1`,
`_2` (precedence), `_error1`, `_default1` (default 20000, read from the
warning), `plasti_tolerance_relative1`, `plasti_tolerance_multi_law1`,
`plasti_cap_warning_incremental1` (C187). Corpus impact
of the default: BACKLOG C112.

## Pending

- The viscoplastic defaults 2 and 30 are hardcoded numbers.
- The membrane loop (`MAX_ITER` 1000) has no report when it ends at its cap.
- The error message does not carry the group number.
