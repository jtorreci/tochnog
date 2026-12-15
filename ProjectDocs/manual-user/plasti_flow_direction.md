# plasti_flow_direction

## Description

For the plasticity laws without an analytic flow direction (among them
`group_materi_plasti_camclay`, `group_materi_plasti_gencam_bonded`,
`group_materi_plasti_cap` and `group_materi_plasti_hardsoil`) Tochnog
computes the plastic flow direction as the numerical derivative of the flow
function with respect to the stress. This page describes that behaviour; it
has no input record of its own.

Since 2026-12-15 (C195) the direction is the symmetric part of that
derivative, as the stress is symmetric.

## Why it matters

Before C195 the laws whose deviatoric stress q reads only the upper shear
components (sigxy, sigxz, sigyz) had a plastic shear flow twice too large.
The result then depended on the orientation of the axes. Example: one hex8,
Cam clay (M 1, kappa 0.02, lambda 0.1), isochoric strain path from p 100,
p0 200:

| frame | before C195: p / q | since C195: p / q | Professional 02-08-2026 |
|---|---|---|---|
| axes | 230.373 / 107.566 | 230.373 / 107.566 | 230.065 / 107.191 |
| rotated 45 degrees about z | 250.884 / 77.236 | 230.373 / 107.566 | 230.200 / 107.255 |
| general rotation | 250.598 / 77.781 | 230.373 / 107.566 | 229.929 / 107.127 |

Results without shear stresses are unchanged. With shear stresses the
results of these laws change: a test of `group_materi_plasti_hardsoil` with
an axisymmetric wall changed by 2e-4 kPa.

## Example

Validation test `validation-suite/test-2026/camclay_frame_rotation1.dat`.
