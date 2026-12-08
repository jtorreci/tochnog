# materi_plasti_kappa — developer notes

## Where

- `materi.cc` `materi()`: `old_kappa = old_unknowns[kap_indx]`; the
  constitutive update (`set_stress`, `plasti.cc`) returns `new_kappa`.
  The kappa block of the nodal assembly (F4 T6f WU2, 2026-10-11) sits
  next to the strain recovery, outside the `|h| > EPS_H` guard:
  absolute numerator `volume * w * new_kappa` and denominator
  `volume * w` (K15, 2026-11-28; before, the increment
  `(new_kappa - old_kappa) / dtime`) with
  `w = strain_recovery_weight()` (the Professional per-element
  least-squares weight F/volume; h for SRI elements), and
  `new_unknowns[kap_indx] = new_kappa` when `options_element_dof -yes`
  (the default) so the integration-point value reaches ELEMENT_INTPNT_DOF.
- `elem.cc` `elem()`: the ELEMENT_INTPNT_DOF read mask (restore of the
  remembered integration-point dofs into `old_unknowns`) and the write
  mask (`element_dof_npoint = new_unknowns`) include
  `(materi_plasti_kappa && i==kap_indx)`.
- `general.cc` `general()`: skips the lumped inertia term and the
  convective terms of `MATERI_PLASTI_KAPPA` (K15, as the absolutely
  recovered stress, `stress_recovery_absolute`).
- `dof.cc` `parallel_new_dof_diagonal()`: ASSIGNS
  `node_dof = node_rhside / node_lhside` for `kap_indx` (instead of `+=`),
  then the existing clamp `kap >= 0`.
- `elem.cc` `elem()`: a currently deleted element contributes neither the
  kappa numerator nor the denominator (as the stress slots).

## K15 (2026-11-28): absolute recovery

The incremental update clamped at 0 every step kept the clipped negative
undershoots of the least-squares extrapolation at the edge of the plastic
zone, and the bias accumulated: `validation_3` (10 iterations) nodal kap
up to 15 % above the Professional 02-08-2026 (nodes 10, 54) while eppxx
agreed to 1e-4. Without the clamp the edge nodes agree to 1e-4 but node
13 goes negative (-0.000227) where the Professional shows 0: the
Professional recovers without bias and clamps. The absolute form does the
same. Corpus differential (35 `materi_plasti_kappa` inputs): nodal kap
of `validation_3_kappa`, `kappa_ip_state1` (now = Professional, before
13 % off) and the new test; `ho_mech3` (GNU-only
`control_mesh_new_mesh`, nodal values mapped to the new mesh) forging
force 17613 -> 17583; `node_rhside` records of the kap slot (now the
absolute numerator); derivative noise below 1e-10 elsewhere. Test
`plasti_kappa_nodal_absolute1` (RED rc 1 / GREEN).

## Defect fixed (F4 T6f WU2)

The ELEMENT_INTPNT_DOF masks omitted `kap_indx`, so `old_kappa` was the h-lumped
NODAL kappa interpolated back to the point (`old_unknowns` holds the
nodal interpolation for every dof outside the masks). The hardening then
read a smeared, lagging value: `validation_3` displacements up to 1.25 %
(of the field maximum) off the Professional, nodal kap 11.6 % off. Fix A
(masks + IP write) brings the solution to the Professional
(displacements within 0.06 %, post_node_result vely -129.353 vs
-129.302, HEAD -128.835); fix B (the recovery weight of the nodal
output) brings the nodal kap within 2.7 % (fix A alone: 16 %, the
h-weighted nodal average of IP values).

Verification:
- `test-2026/kappa_ip_state1` (two quad4, von Mises + kap hardening):
  HEAD rc 1 (node 1 reaction -11.85835 vs Pro -11.91214), fix rc 0
  (-11.91338); nodal kap node 1 4.555e-3 vs Pro 4.635e-3 (HEAD 3.463e-3).
  Fix A alone passes the reactions but not the nodal kap.
- `test-2014/validation_3_kappa`: Pro targets post_node_result vely,
  disx/disy, kap node 1; HEAD rc 1, fix rc 0.

## Value seen by the plasticity rules (C151, 2026-12-06)

The plasticity rules of the return read `kappa` of the previous global
iteration at the integration point (`elem.cc`, `ELEMENT_INTPNT_DOF`
VERSION_NEW; `stress.cc` `hist_unknowns`), as the Professional 02-08-2026.
The hardening-soil `gamma_p` keeps the step-start value plus the return's
own increment (the Professional hardsoil result does not depend on the
iteration count). See dev/group_materi_plasti_mohr_coul_hardening_softening.

## Hardcoded / pending

- `kapsh_indx`, `cap1_indx`, the `rho` block, `dam_indx` and the Maxwell
  `mstres_indx` block had the same defect; fixed with the same pattern in
  C68 (F4 T6f, 2026-10-12): one block right after this kappa block (see
  `nodal_strain_recovery.md`).
- `kapsh`, `c1his`, `rho`, `dam` and the other recovered states keep the
  incremental form (not measured against the Professional).
