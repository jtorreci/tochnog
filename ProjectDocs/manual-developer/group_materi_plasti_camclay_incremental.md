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

## Flow direction and consistency (C191, 2026-12-15)

- `Camclay_incremental::give_matrix()` differentiates f numerically with
  `give_f()`, where p0 depends on p at constant e. That normal is right for the
  consistency and the intersection, but not for the flow: dg adds
  M^2 kappa/(lambda-kappa) p0/3 to the normal components (constant p0).
- e follows the total strain, so the consistency is
  df/dsig C (d_ept - L dg) + df/de (1+e) tr(d_ept) = 0. The second term is the
  new argument `dfdept` of `make_matrix_Cep()` (H = 0). It is exact for every
  elasticity. Taking the hardening from the plastic strain assumes
  K = (1+e) p / kappa: with E 40000 the stress left the yield surface by 3 %.
- `Count::controll_plasti()` adds the same history term to the loading check.
- The matrix for the equation solver (`usematrix -yes`, the call with
  `elpl_matrix`) is not the consistent one: it is the symmetric matrix with
  flow = normal and H from the plastic strain. With the consistent matrix the
  iterations on `camclay_incremental_usematrix1` overshot into tension and gave
  `nan`. The converged result does not depend on this matrix, apart from points
  that switch between elastic and plastic: with e 0.6 on the same mesh the
  iterations with the matrix settle 0.6 % away from those without it.
- Not corrected (BACKLOG C195): q and the numerical derivative use only the
  upper shear components, so the shear part of the flow is twice too large and
  the result depends on the frame. `group_materi_plasti_camclay` does the same.
- `tskh` and `aitskh` pass no `dfdept` and have an empty `elastic_hisv()`.

## Intersection with the yield surface (C192, 2026-12-15)

`Forw_eul_substep::calc_results()` keeps the bracket [alpha_in, alpha_out] (f<0
and f>0, at the start 0 and 1) during the Newton iterations and bisects when the
new alpha is outside it or is nan. f is negative at the start of the step and
positive at its end, so the root is inside. Shared with `tskh` and `aitskh`.
The search runs only when f < 0 at the start: a step that starts on the
surface and crosses it to the other side stays elastic (BACKLOG C196).

## Hardcoded

Error 1e-5 (absolute), 2 to 5000000 substeps, `LIMITF` 1e-5 (absolute) and
`MAX_INTERSEC_ITER` 40 for the intersection with the yield surface, numerical
derivative step 1e-5 of the stress size.

## Pending

- The absolute tolerances depend on the units (compare C187).
- `exit(1)` on input errors instead of `exit_tn_on_error()`.
