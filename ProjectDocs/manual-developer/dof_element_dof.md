# dof_element_dof (developer)

- Enum `DOF_ELEMENT_DOF` (`tochnog.h` / `tochnog-mod.h`, before `LAST_DUMMY`),
  registered in `database.cc` next to `DOF_TYPE`: INTEGER, length `nuknwn`
  (one per dof slot, like `DOF_LABEL`), `print_only`, `no_index`, class DOF.
- Filled in `input.cc` `input()` right after the `DOF_LABEL` / `DOF_TYPE` /
  `DOF_PRINCIPAL` PUTs, from `dof_type[]`: `-YES` when the type is in the
  `element_intpnt_dof` restore set of `elem.cc` (the
  `if(element_dof_initialised)` block: history variables, stress, elastic /
  plastic / total / intergranular strain, kappa, kappa_shear, cap1 history,
  damage, rho, Maxwell stress, softvar local / nonlocal), `-NO` otherwise.
  It does not depend on `options_element_dof` (Professional probe a_no).
- Hardcoded: the list of dof types is a copy of the `elem.cc` restore
  condition written with dof types instead of index ranges.

Verification: Professional 02-08-2026 probes f5/v5b `a_def`, `a_yes`,
`a_no` (record identical for -yes/-no; `-only` aborts in the Professional),
`g_*` (one extra dof each: elasti/plasti/total strain, work, kappa_shear,
f, rho, history variables, void). Tests `dof_element_dof1/2`
(`scripts/build_safe.sh`, `dof_element_dof_check`).

Pending refactoring: the restore condition of `elem.cc` uses index ranges
(`epe_indx` .. `+MDIM*MDIM`, which reach 3 slots past a 6-component strain
block); a shared helper `dof_is_element_dof(iuknwn)` used by both places
would remove the duplicated list.

`materi_plasti_f` and `materi_work` (2026-11-25): `-yes` in `input.cc`;
`materi.cc` writes `new_unknowns[f_indx]` / `[work_indx]` (work = the step
increment (new_sig-old_sig):inc_ept, f = the law value, 0 without a law)
under `options_element_dof`, their nodal rhside uses
`strain_recovery_weight` (and `general.cc` the same weight in the
denominator), and `elem.cc` lists them explicitly in the
`element_intpnt_dof` restore/store sets. Before, they were only stored
because the 9-slot `epp_indx` window of those lists runs past the 6
plastic strain slots (it also covers the first stress slot; left as is,
BACKLOG C103).
The nodal f is read by the nonlocal `fn` (`nonloc.cc`) and the gradient
term (`plasti.cc`): nonlocal models changed with this fix (owner accepted,
2026-11-25; test `materi_plasti_f_nonlocal_recovery1`).

Differences: the Professional marks `void` (`materi_void_fraction`) `-yes`
and the GNU `-no`, because the GNU evolves the void at the nodes. The other
non-principal dofs agree (`gvelx`, `gvely`, `saturation` are `-no` in both;
probe des2 2026-12-06). The Professional's integration-point void loses the
start value, so the GNU keeps its nodal void: DIVERGENCES class D
VOID-START-LOST (DOF-ELEMENT-DOF-SET closed 2026-12-06).
