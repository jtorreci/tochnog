# group_materi_failure_void_fraction (+ alias del nombre GNU)

## Implementación

- **Renombre del name[]**: `database.cc` —
  `name[GROUP_MATERI_FAILURE_VOIDFRACTION]` cambia de
  `"group_materi_failure_voidfraction"` (sin underscore) a la ortografía
  Professional `"group_materi_failure_void_fraction"`.
- **Alias legacy en `db_number()`** (database.cc):

  ```c
  else if ( !strcmp( str, "group_materi_failure_voidfraction" ) )
    return GROUP_MATERI_FAILURE_VOIDFRACTION;
  ```

- **Física** (`failure()` en failure.cc): `tmp = |void_fraction|`
  (dof `materi_void_fraction`, `void_indx`); falla cuando
  `tmp > threshold` -> `ELEMENT_DELETE_TIMES` + borrado gradual con
  `delete_time`. La fracción de vacíos evoluciona con la deformación
  plástica volumétrica en materi.cc
  (`tmp = volume*h*(1-void)*void*(inc_epp volumétrico)`); sin plasticidad
  se queda en su valor inicial (node_dof).
- **check.cc**: `GROUP_MATERI_FAILURE_VOIDFRACTION` requiere
  `materi_void_fraction`.

## Validación

- `mvoid.dat` (threshold 0.9): void inicial 0.3 via
  `node_dof -ra -from 1 -to 4 -ra` (11 valores por nodo: velx vely velix
  veliy + 6 de stress + void) -> `0.3 > 0.9` falso -> intacto,
  `sigma_xx = -0.5769` EXACTO.
- `mvoid_low.dat` (threshold 0.2): `0.3 > 0.2` en el primer timestep ->
  `element_delete_times[0] = 0.05` (target genérico
  `-element_delete_times 1 0`).

## Gotchas

- **node_dof con rango**: `node_dof -ra 1 4 -ra` asigna los valores solo
  a los nodos 1 y 4 (parser); la forma correcta es
  `node_dof -ra -from 1 -to 4 -ra`. Diagnóstico con print del
  average_node_dof dentro de failure() (void 0.15 = media de nodos 0.3/0).
- El post_point interpola el dof escalar void dando 0.15 (mitad del valor
  nodal 0.3) — el criterio de fallo usa los valores NODALES
  (average_node_dof), que son los correctos.
- El void dof participa en el solve (unknown): su residual es 0 sin
  plasticidad, por lo que se conserva el valor inicial.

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
- **VOID-START-LOST** (class D, owner 2026-12-06). The start void fraction
  of `group_materi_plasti_gurson` / `group_materi_failure_void_fraction`
  (given by `node_dof`) is kept by the GNU and evolved at the nodes with
  the manual's rate equation. The Professional 02-08-2026 loses it in every
  input form tried (`node_dof` alone; with `global_element_dof_apply` and
  `global_element_dof_from_node_dof -yes`; `element_intpnt_dof` in the
  input): the void stays 0, Gurson behaves as von Mises (plane-strain
  tension sigxx 1.15471 = 2/sqrt(3), GNU 1.03826 with start void 0.05) and
  `mvoid_low` never fails the element (with several threads the
  Professional aborts with "Program error detected for data item:
  element_rhside_delete"). Test `test-2026/gurson_void_start1` pins the GNU
  result.
