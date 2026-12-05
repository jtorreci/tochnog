# group_interface_groundflow_total_pressure_tension

## Files and functions

- `interface.cc` — `interface_element()`, just before the mechanical
  assembly loop: `crack_pres_ip[ns1]` (one value per facing pair). When
  `materi_velocity`, `groundflow_pressure` and the record are active, for
  every pair with `strain_eff_ip[i] > strain_normal_minimum`:
  - `p_pore` = mean of `groundflow_phreatic_coord()` total pressure of the
    two nodes (head minus `rho*g_vert*z`, the same helper as materi.cc for
    the continuum pore pressure);
  - `p_static = g_vert * rho_w * (water_height - z_pair)`, clamped to <= 0;
  - `crack_pres_ip[i]` = the one with the larger absolute value.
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
  with analytic targets (1e-10); fails on the previous binary.

## Hardcoded parameters / pending refactorings

- Explicit load (rhs only): no tangent term for the dependence of `P` on
  the head; converges in the Newton-like iterations because `P` is
  independent of the displacement.
- The continuum (`-materi` groups) adds the pore pressure to its total
  stress also next to a closed interface, while the interface carries no
  pore pressure when closed (pre-existing; candidate side item, see
  BACKLOG VG-SUCTION-DOF).
