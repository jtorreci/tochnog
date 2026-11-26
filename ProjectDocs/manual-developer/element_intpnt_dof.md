# element_intpnt_dof (developer)

The integration-point storage of `options_element_dof` /
`global_element_dof_apply`, renamed from `ELEMENT_DOF` in F5 T2 V5; it is
documented together with the new nodal `element_dof` in
[element_dof.md](element_dof.md).

- Enum `ELEMENT_INTPNT_DOF` (`tochnog.h` / `tochnog-mod.h`, before
  `LAST_DUMMY`), registered in `database.cc` ("element_intpnt_dof", DOUBLE,
  `npointmax*nuknwn`, `version_all`, not fixed length).
- Written by `elem.cc` (`npoint*nuknwn`, VERSION_NEW), read by `elem.cc`,
  `nonloc.cc`, `calcul_force.cc`, `delete.cc`; zero-initialised by `top.cc`,
  `input.cc`, `generate.cc`, `create.cc`; copied by `mesh.cc`; trimmed to
  the element's points by `miscel.cc` `element_dof_nodal_set()`.

## Slots (2026-11-27, ELEMENT-INTPNT-DOF-TEMPERATURE)

- `elem.cc` writes, per point, the material states of its copy list plus
  every principal dof (`dof_principal[i]>=0`: velocity, temperature,
  pressure, the interpolated `new_unknowns`); the displacement is not
  written and keeps the initial 0 (= Professional 02-08-2026).
- The strain blocks of the copy and restore lists are guarded with
  `index>=0`: an unused block has the index -1, and `i>=-1 && i<8` took the
  slots 0..7 (velocity, displacement) into the record and back into
  `old_unknowns`.

