# group_materi_elasti_poisson (developer)

## Input check (C194, 2026-12-15)

- `check_elasti_poisson()` in `check.cc`, called from `input.cc` after
  `check_bounda_time_until_value()`, prototype in `tochnog.h`.
- It loops over the active indices of `GROUP_MATERI_ELASTI_POISSON` and
  stops with `exit_tn_on_error()` when the value is exactly 0.5, 1 or -1. The message is the Professional one: "Error, illegal poisson ratio
  detected.", followed by the group index.
- Only groups that an element uses (`ELEMENT_GROUP`, default 0) are checked:
  the Professional runs an input with an unused group of poisson 0.5 (C194
  verifier). Test `elasti_poisson_unused_group1` (run_ok, sigxx -25).
- The limits come from probes of the Professional 02-08-2026 (one hex8,
  E 1000, isotropic compression): it stops on 0.5 and 1 and runs on
  0.4999, 0.6, 1.5, 0, -0.99, -1 and -1.5. The GNU stresses equal the
  Professional ones for all accepted values except -1 (Professional 0), which
  the GNU rejects since 2026-12-17: the shear modulus E/(2(1+nu)) divides by
  zero (class A row ELASTI-POISSON-MINUS-ONE, test `elasti_poisson_illegal3`).
- Hardcoded: the three exact values 0.5, 1 and -1 (exact floating comparison,
  as the Professional accepts 0.4999).
- Tests: `validation-suite/test-2026/elasti_poisson_illegal1.dat` (0.5) and
  `elasti_poisson_illegal2.dat` (1), both `expected_error_ok` in
  `scripts/build_safe.sh`.

## Pending

- Other Poisson records (`group_truss_elasti_poisson`,
  `group_materi_elasti_camclay_poisson`,
  `group_materi_elasti_volumetric_poisson`) have no such check; their
  Professional limits were not probed.
