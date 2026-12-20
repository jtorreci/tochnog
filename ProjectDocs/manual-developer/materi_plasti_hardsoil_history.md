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
- **Update** (since 2026-12-18, HSHIS-NON-HARDSOIL): an integration-point
  state, as `materi_plasti_cap1_history`. `set_stress()` (`stress.cc`),
  in a group with `group_materi_elasti_hardsoil`, sets it at its end to
  `max(hshis_old, |p|)` of the returned stress (C208, 2026-12-19; before,
  the largest estimate `|p_est|` of the E50/Eur decision over the
  iterations of the step, which could overshoot the converged pressure
  and put the next loading step inside the history).
  Elsewhere it keeps its value. `materi()` (`materi.cc`) adds the lumped
  increment `volume * w_rec * (new - old) / dtime` to the element
  right-hand side.
  `general.cc` treats the dof like the other states (inertia 1, recovery
  weight, convection), `elem.cc` restores it from `element_intpnt_dof`,
  `input.cc` marks it in `dof_element_dof`. A node shared with a
  non-hardsoil element gets the recovery of the integration-point values.
  Until 2026-12-19 this was not the element mean (verifier 2026-12-18: 1 %
  in the axisymmetric test, 16 % after `control_restart`, 17 % in a 3D
  hex8 model; class B row HSHIS-SHARED-NODE): the hardening gamma_p (C157)
  reads the step-start `materi_strain_plasti_hardsoil`, which `elem.cc`
  did not restore from `element_intpnt_dof`, so the integration points of
  the hardsoil element took the plastic strain interpolated from the
  nodes, including the zero of the elastic neighbour at shared nodes, and
  the hardsoil state became non-uniform. `elem.cc` now restores the 6*nder
  components of `hsepp_indx` with the other integration-point states (both
  restore lists); the shared node is then the exact mean, as the
  Professional, in 2D and 3D (`hardsoil_epp_shared_node1`). With `options_element_dof -no` the
  shared node takes the hardsoil value (non-default option, same design
  as cap1 and damage). C211 (2026-12-20): an element whose
  `ELEMENT_DOF_INITIALISED` is 0 (after `control_restart`, which clears it,
  or a mesh change) is rebuilt from the node dofs; `elem.cc` interpolated
  the NEW hshis from the nodes too, and the shared node already held the
  increment the hardsoil element assembled in the same step, so an elastic
  neighbour (whose law never updates hshis) assembled it again as its own
  increment: shared node 22.02 above the mean after a restart. `elem.cc`
  now starts hshis at the step-start value in that branch as well
  (`else if ( materi_plasti_hardsoil_history )`); the restarted run equals
  the same run from the start (`hardsoil_restart_shared_node1`). A fresh
  run is not affected: `top.cc` creates a zero integration-point record
  and sets the flag to 1. The nodal max of `dof.cc` and
  of the post-solve refresh in `top.cc` now updates only `sph`.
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
- Until 2026-12-18 the GNU updated `hshis` at every node with a stress,
  also outside a hardsoil material (other/stress_pressure_factor: hshis
  1.0167, Professional 0). Probe of 2026-12-18 (one hardsoil and one
  elastic quad4): the Professional keeps the reset value at the elastic
  nodes and gives the mean (hshis(1) - 100) / 2 at the shared nodes, the
  lumped recovery of an integration-point state. With Eur = E50 (hshis
  cannot change the stresses) the GNU gives the same stresses before and
  after the change, hshis -100 / 160.40 against Professional -100 /
  223.98, both = (hshis(1) - 100) / 2 of their own stresses. The
  hardsoil stresses of that model differ (node 1 sigyy -802.7 against
  -1054.1, BACKLOG C207); two linear elastic groups agree exactly.
- The value read by the elastic block is `old_unknowns[hshis_indx]` (the
  maximum at the START of the step, restored from the integration
  point); the new value is set after the decision, so the decision
  compares against the history EXCLUDING the current step (same
  reasoning as lot 6).
- E50/Eur study (2026-12-18, triaxial loading of
  `hardsoil_stress_pressure_history_both1`, 6000 decisions): with the old
  nodal history the switch took Eur 128 times although the loading is
  monotonic (from step 13: `|p_est|` 100.127 below the extrapolated nodal
  maximum 102.994); with the integration-point history 0 times. The old
  results were closer to the Professional by chance. Node 1 sigyy: old
  -368.8087, new -368.4642, Professional -369.0125;
  `group_materi_plasti_bounda_hardsoil1`: old -223.566, new -221.198,
  Professional -224.439. The remaining difference is in the hardsoil law:
  the stiffness base (class D HARDSOIL-STIFF-BASE) and the hardening with
  Eur != E50 (BACKLOG C208).
