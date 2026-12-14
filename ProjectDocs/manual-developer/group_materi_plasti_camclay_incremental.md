# group_materi_plasti_camclay_incremental (developer)

`plasti_i.cc` (D. Masin): interface `plasti_incr()`, called by `set_stress()`
(`stress.cc`) instead of the plastic loop for `camclay_incremental`, `tskh` and
`aitskh`.

## Structure

- Models: `Plasti_rule` -> `Camclay_incremental`, `Tskh_general_plasti`.
- Schemes: `F_euler_errorc` (default, or with `feerror`) and
  `Forw_eul_substep` (`fesubsteps`). `F_euler_errorc::apply_errorc()` doubles
  the number of substeps until the first substep, taken in one and in two
  steps, differs by less than `sigerror`; then all substeps are run.
- `inic_hisv( hisv, only_substep )`: false at the start of a step (append the
  history to `vari.hisv`), true when a scheme goes back to the start state
  (`vari.hisv` is already set and `hisv` is a dummy of length 1).

## Shared state (C189, 2026-12-14)

- `vari`, `errorc`, `countv`, `ischem`, `vector_plasti` and the three model
  objects are `static thread_local`: `plasti_incr()` runs in the parallel
  element loop. The constructor of `vari` stores the addresses of the model
  objects in `vector_plasti`, so these must be defined before `vari`.
- The worker threads live for the whole run, so this state stays between
  calls. `plasti_incr()` first resets the controls
  (`F_euler_errorc_data::set_default_controls()`, `vari.usematrix`); otherwise
  a group without control records uses those of the previous element.
- `Camclay_incremental::give_f()` adds the hardening of `d_epp` to p0 only
  with `recount_hisv` (update after a step). In a yield check `vari.d_epp` is
  still the increment of the previous substep, point or element; it changed
  the elastic/plastic decision (stress up to 0.5 of 40 in a non-uniform mesh).
- The update of `hisv1` and `new_substeps` depend on `vari.plasti`, not on
  f>0: on the yield surface the sign of f is round-off.
- Test threads and element order with a non-uniform strain field. `tskh` and
  `aitskh` amplify round-off there: compare with a slightly perturbed 1-thread
  run (C189 verifier).
- `vari.other_f` is empty for `camclay_incremental` (`..._printf`).

## Void ratio in elastic steps (C190, 2026-12-15)

- `Plasti_rule::elastic_hisv( start_hisv, alpha )` sets the history after the
  fraction alpha of an elastic step. `Forw_eul_substep::calc_results()` calls it
  before the yield check of the elastic trial (alpha 1) and in each iteration
  for the intersection with the yield surface; the plastic rest of the step
  starts from that history.
- It returns df/dalpha caused by the history. `give_matrix()` gives df/dsig at
  constant e; without this term the iteration does not use the exact slope.
- `Camclay_incremental` uses the volume strain update of `give_f()`. The default
  is empty for `tskh` and `aitskh`: their `give_f()` derives e from the stress
  in every call (checked: e equal to the state relation within 2e-4, first
  order in the substep).

## Hardcoded

Error 1e-5 (absolute), 2 to 5000000 substeps, `LIMITF` 1e-5 (absolute) and
`MAX_INTERSEC_ITER` 40 for the intersection with the yield surface, numerical
derivative step 1e-5 of the stress size.

## Pending

- C191: `give_matrix()` differentiates f numerically with `give_f()`, where p0
  depends on p at constant e. The flow direction then has the extra volumetric
  part M^2 kappa/(lambda-kappa) p0. Adding M^2 kappa/(lambda-kappa) p0/3 to the
  normal components for the plastic step gave the oedometer result of
  `group_materi_plasti_camclay` (q 85.50 against 85.35). The intersection
  iteration must keep the derivative at constant e.
- The absolute tolerances depend on the units (compare C187).
- `exit(1)` on input errors instead of `exit_tn_on_error()`.
