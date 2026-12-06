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

## Interface and -empty elements (2026-12-06, ELEMENT-INTPNT-DOF-ZERO-RECORD)

- `miscel.cc` `element_dof_interface_set()` (called by
  `element_dof_nodal_set()` for a `group_interface` element, step end,
  VERSION_NORMAL): reads `ELEMENT_INTPNT_NPOINT` / `ELEMENT_INTPNT_H`
  (`polynom.cc` `element_intpnt_interface()`: 1/2 on both nodes of each
  facing pair), interpolates the principal dofs, and maps
  `ELEMENT_INTERFACE_INTPNT_STRESS` (`stres_indx` slots, with
  `materi_stress`) and `ELEMENT_INTERFACE_INTPNT_STRAIN` (`ept_indx`
  slots, with `materi_strain_total`) to global axes with
  `ELEMENT_INTERFACE_INTPNT_DIRECTION` (n, t1, t2; 2D: (sn, t), 3D:
  (sn, t1, t2)). Writes `ELEMENT_INTPNT_DOF` (`npoint*nuknwn`) and
  `ELEMENT_DOF` (per node: its principal dofs, the other slots of the
  point with the largest h for that node). The average follows from
  `element_intpnt_set()`.
- `groundfl.cc` `group_type_only_empty()` (every `group_type` entry
  `-empty`): `element_dof_nodal_set()` deletes `ELEMENT_INTPNT_DOF` /
  `ELEMENT_DOF`, `element_intpnt_set()` writes no `element_intpnt_*`.
- Professional 02-08-2026 probes (scratch zr: 2D quad4 along x and along
  (0.6, 0.8), quad6, 3D hex8 / prism6 / hex18, inclined hex8 with 3D
  velocities, -empty bar2 / quad4): = Professional to 5e-8 (the
  Professional's own interface stress round-off). Differential on the 89
  suite inputs with interfaces or -empty groups: no other record changes.
- Not reproduced: the Professional writes `eptxx` 1.000000000002e-14 for an
  interface along x (0 in the GNU; noise, absent for an inclined one); its
  `-quad6` interface has 0 stress at the third point (its own
  `element_interface_intpnt_stress`), so the records differ there by the
  interface stress itself, not by this mapping.
- Pending: `-none` group types are not treated as `-empty` (not measured);
  `global_element_dof_apply -no` not compared.
