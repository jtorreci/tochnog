# group_beam_inertia

## Where

- Registration: `database.cc` — `GROUP_BEAM_INERTIA` variable length
  1..3 (fixed_length 0); the length is not enforced by the parser.
- Consumption: `beam.cc` (`beam()`), which reads up to 3 values and
  uses `I = value[1]` (Izz) when 2+ values are given, `I = value[0]`
  for the legacy single-value form. The beam matrix is the standard
  Euler-Bernoulli axial + 2D bending matrix in (UX, UY, ROTZ).
- Memory: `beam.cc` maps `-total_linear` onto
  `-UPDATED_WITHOUT_ROTATION` (linear kinematics, initial coordinates
  fixed) before the type check.
- 2D out-of-plane rotation names: `database.cc` `db_initialize()`
  registers `rotx` and `roty` after the dof labels when `ndim==2` and
  `beam_rotation` is set, as words without a dof (no `dof_label`
  entry). `bounda()` (`bounda.cc`) skips them in a `bounda_dof` /
  `bounda_unknown` record, next to `-veln`. The Professional 2D beam
  keeps three rotation unknowns and its inputs fix `-rotx -roty`;
  until 2026-12-01 the GNU mapped both names onto `rotz`, which
  clamped the in-plane rotation (ROT2D-OUT-OF-PLANE, test
  `beam_2d_rotxy_free1`). A `bounda_force` on them still fails as an
  unknown dof.

## Design notes

The Professional truss_beam is a full 3D frame element; the GNU beam
is 2D. A/B against the Professional binary (probe with
`group_beam_inertia 0 1. 100. 1.`) showed the in-plane (x-y) bending
uses `Izz` — value 2 — so the GNU consumption reads exactly that
slot. trubea2/trubea3 need OUT-OF-plane bending (3D beam) — PENDING
(the GNU beam has no stiffness for the transverse direction, the
system is singular).

## Pending

- Full 3D truss_beam (bending about both transverse axes + torsion) —
  blockers of trubea2/trubea3.
- `group_beam_direction_z*` and shear-deformable options.

## Differences with the Professional version

- **3D beam**: resolved in F5 T2 V4d (2026-11-02, BACKLOG C37): every 3D
  beam is the full 3D beam (`Iyy Izz J` all used) with the Professional
  default local axes; see [group_beam_direction_z](group_beam_direction_z.md).
  Index: [DIVERGENCES-PROFESSIONAL.md](../DIVERGENCES-PROFESSIONAL.md).
