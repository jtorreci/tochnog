# materi_plasti_hardsoil_history

## Implementación

- **Initia**: new branch in the initia parser in `input.cc` (after
  `materi_plasti_cap1_history`). It sets the global flag
  `materi_plasti_hardsoil_history` (initia.cc) and allocates the dof:
  `hshis_indx = unknown_indx; n = 1; dof_type = -MATERI_PLASTI_HARDSOIL_HISTORY`
  (basename `hshis` in `database.cc` since C157, 2026-12-08, the
  Professional name; before `sph`). Its own index `hshis_indx` (C171,
  2026-12-08); before it shared `sph_indx` with
  `materi_stress_pressure_history`, whose basename stays `sph`.
- **Update**: `dof.cc` (`parallel_new_dof_diagonal`): the running
  maximum of |p| over the stress dofs is written into the `sph` dof and
  the `hshis` dof (each only when its record is declared; the same in
  the post-solve stress refresh of `top.cc`), gated on `(materi_stress_pressure_history ||
  materi_plasti_hardsoil_history) && materi_stress` (the same block as
  the lot 6 sph update, condition extended). No equation in
  `general.cc` (the dof is driven only by this update, pattern of
  `materi_stress_pressure_history`).
- **Basename**: `hshis` (Professional example `other/hardsoil1` resets
  `-hshis`; the manual gives no basename). Dof names are registered from
  the basename only, so every lookup and output label follows it.
- **check.cc**: `MATERI_PLASTI_HARDSOIL_HISTORY` requires
  `materi_stress` (the update reads the stress dofs).
- **Enum**: `MATERI_PLASTI_HARDSOIL_HISTORY` in `tochnog.h` /
  `tochnog-mod.h` (after `MATERI_PLASTI_CAP1_HISTORY`).

## Física

The manual (4.22): "The history variable abs(p) ... It contains the
maximum pressure history." Same concept as `materi_stress_pressure_history`
(4.50): both track the running maximum of |p| (`p = -sig_mean`,
positive in compression). The hardsoil elastic law uses it for the
E50/Eur (first loading vs unloading/reloading) switch.

## Gotchas

- C171 (2026-12-08): the two initias used to share `sph_indx`; with both
  present each allocated its own slot but `sph_indx` pointed to the LAST
  one, so the first-declared dof stayed at its initial value and a
  `control_reset_dof -hshis` reached a dof the E50/Eur switch did not
  read. The Professional keeps two dofs (other/hardsoil1 with both
  records: hshis = stres_pres_his = 189.7098; other/stress_pressure_factor
  with both: stres_pres_his 1.0167, hshis 0 outside a hardsoil material).
  Now `hshis_indx` is separate; test
  `hardsoil_stress_pressure_history_both1` (RED: hshis -100).
- The GNU updates `hshis` at every node with a stress, also outside a
  hardsoil material (other/stress_pressure_factor with both records:
  hshis 1.0167, Professional 0; DIVERGENCES HSHIS-NON-HARDSOIL, class B).
- The value read by the elastic block is `old_unknowns[hshis_indx]` (the
  interpolated maximum at the START of the step); the dof is raised
  during the step by `dof.cc`, so the decision compares against the
  history EXCLUDING the current step (same reasoning as lot 6).
