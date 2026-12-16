# group_materi_plasti_mohr_coul_direct_hardening_softening

## Implementation

- **Enum**: `GROUP_MATERI_PLASTI_MOHR_COUL_DIRECT_HARDENING_SOFTENING`
  in tochnog.h and tochnog-mod.h (in sync; right after
  `GROUP_MATERI_PLASTI_MOHR_COUL_HARDENING_SOFTENING`).
- **Registration** (database.cc): DOUBLE_PRECISION, length 7,
  MATERI class, requires GROUP_TYPE.
- **Consumption** (`plasti.cc`, `mohr_coul_hs_data()`, C199): reads the
  non-direct record or else this one, and converts the angles (indices 0, 2,
  3, 5 = phi_0, phiflow_0, phi_1, phiflow_1) with `PIRAD/180.` before the
  interpolation. `plasti_rule()` and the edge / apex return
  (`stress.cc` `mohr_coul_edge_dir()`) both use it.
- **Hardening variable**: it reads `unknowns[kapsh_indx]`
  when `materi_plasti_kappa_shear` is declared, else
  `unknowns[kap_indx]` (manual 6.731: the hardening variable is the
  shear plastic strain kappa_shear).

## Verification

- dam_building: parses and runs with the record
  `0. 16.5 0. 0. 12. 0. 0.18` (angles 0 deg, cohesion 16.5 -> 12 kPa).
  The full model exceeds the corpus time budget (~10 minutes vs 45 s),
  so the rc=0 check is not reachable in the corpus; the record, the
  degree conversion and the kappa_shear hardening are exercised.

- `validation-suite/test-2026/mohr_coul_hs_near_edge_direct1.dat` (C199):
  hardening near an edge, degrees, analytic Koiter return.
