# group_interface_groundflow_total_pressure_tension

## Files and functions

- `interface.cc` — `interface_element()`, just before the mechanical
  assembly loop: `crack_pres_ip[ns1]` (one value per facing pair), computed
  for an interface group with `-materi` (`group_type_has`) when
  `materi_velocity` and `groundflow_pressure` are active:
  - with `-groundflow`: `crack_pres_ip[i]` = mean of the
    `groundflow_phreatic_coord()` total pressures of the two nodes
    (GF-PORE-PRESSURE-GROUPS, open or closed);
  - with this record and `strain_eff_ip[i] > strain_normal_minimum`:
    `p_static = g_vert * rho_w * (water_height - z_pair)`, clamped to <= 0,
    replaces it when larger in absolute value.
  The assembly uses `s_normal_i = stress_normal_ip[i] + crack_pres_ip[i]`
  for the rhs only (explicit load, no matrix term); the recorded stress
  `stress_normal_ip` stays the contact stress.
- `database.cc` — record: DOUBLE, length 2, GROUNDFLOW class, requires
  `GROUP_INTERFACE`.

## Implementation details

- Sign: the normal points from side 1 to side 2 and the side-1 force is
  `+w*sigma_n*n`; a compression-negative `P` therefore pushes the faces
  apart.
- Opening check per pair on `strain_eff_ip` (accumulated normal strain with
  this step's increment, minus thermal expansion), the same value as the
  gap / tension state.
- Removed 2026-12-05: the old term added `static - pres_n` to the groundflow
  rhs (a flow source) and tested the scalar `strain_eff`, which was never
  assigned (always 0), so it was dead for `strain_normal_minimum >= 0`.
  Differential on the 42 interface inputs of the suite: identical.
- The Professional 02-08-2026 ignores the record (class D, VG-SUCTION-DOF).

## Verification

- `test-2026/interface_groundflow_total_pressure_tension1`: three columns
  with analytic targets (1e-10: 0.005 / 0.002 / 0.002, re-derived with
  GF-PORE-PRESSURE-GROUPS); fails on the previous binaries.

## Hardcoded parameters / pending refactorings

- Explicit load (rhs only): no tangent term for the dependence of `P` on
  the head; converges in the Newton-like iterations because `P` is
  independent of the displacement.
- The pore pressure of `-groundflow` continuum groups and interfaces:
  [groundflow_pore_pressure_groups](groundflow_pore_pressure_groups.md).
