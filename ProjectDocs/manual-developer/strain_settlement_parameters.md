# strain_settlement_parameters

## Implementación

- **Función**: `strain_settlement_creep()` in `materi.cc`. Called at the end
  of `set_deften_etc()`: adds the creep strain increment to `inc_ept` and
  updates `new_ept = old_ept + inc_ept`. Vertical component (y in 2D = index
  [4], z in 3D = index [8]), added once; horizontal components (xx; xx and yy in
  3D) scaled by `lateral_factor`. The vertical double count in 3D and the
  lateral term on yy in 2D were removed on 2026-12-26 (backlog C228).
- **Keywords** (data_class CONTROL, index 0) in `database.cc`:
  `strain_settlement_parameters` (DOUBLE 6), `_element_group` (INTEGER
  variable), `strain_settlement_diagram` (DOUBLE variable),
  `_diagram_dof` (INTEGER 1), `_diagram_number` (INTEGER 1). Enums in
  `tochnog.h` (between `STEP` and `STRESS`).
- **Ley de creep** (decisión 2026-08-18, el OCR del manual es ambiguo):
  `eps_zz(t) = Ar*(t/t_ref)^n/(t_plus+(t/t_ref)^n)`, saturada. `t` = tiempo
  desde la activación del elemento (`mesh_activate_gravity_time` o el global
  start). El incremento por paso es `eps(t_new)-eps(t_old)`.
- **Diagrama**: `strain_settlement_diagram` + `_dof` + `_number` hacen que un
  parámetro (1=time_plus, 2=Ar, 3=t_ref, 4=n, 5=lateral) dependa de un dof
  del primer nodo del elemento, vía `table_xy`.

## Validación

- `strain_settle_3d` (hex8, lateral 0.5) and `strain_settle_lat2d` (quad4,
  lateral 0.5): the vertical displacement of the top is -0.000263, the same as
  `strain_settle`; before C228 they gave -0.000526 and -0.000395.
- `strain_settle`: quad4 con creep (Ar=0.01, t_plus=1, t_ref=1, n=1) → disy
  del nodo superior ≈ -0.000263 (el creep comprime la columna; sin el record
  disy=0).
- `strain_settle_diag`: `_diagram` hace Ar=0.02 (el doble) → disy ≈ -0.000526.

## Differences with the Professional version

- **GNU extensions the Professional ignores** (GNU extension / input
  dialect; AUDIT K16, K09). GNU: The GNU-only records exercised by the tests
  `strain_settle`, `mfactor`, `mdirect_gate`, `transv1`, `-empty` groups
  (`temp4/5`), `mvoid*`, `cmat_gate`, and the record
  `groundflow_pressure_atmospheric`
  act and meet the GNU analytic targets. Professional 02-08-2026: Returns
  the unmodified state (cannot tell a Pro defect from a different Pro
  syntax). Status: GNU extensions; kept. Index:
  [DIVERGENCES-PROFESSIONAL.md](../DIVERGENCES-PROFESSIONAL.md).
