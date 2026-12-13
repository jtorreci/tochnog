# group_groundflow_permeability_vertical_stress

## Files and functions

- `groundda.cc` — `groundflow_data()`: when
  `GROUP_GROUNDFLOW_PERMEABILITY_VERTICAL_STRESS` is active it reads the 5
  parameters (`a b sig0 minimum maximum`) and takes
  `sigv = materi_ip_stress_current[stress_indx(ndim-1,ndim-1)]`, the
  constitutive stress of the current integration point, when
  `materi_ip_stress_current_valid`; else `sigv = 0`.
  `kp = a / pow(|sigv|/sig0, b)`, clamped to `[minimum, maximum]`, applied
  to all components of `pe`; `|sigv| <= 1e-10` keeps the base permeability.
- `materi.cc` — `materi()`, stress block: stores the final constitutive
  stress `new_sig` of the point in the thread-local
  `materi_ip_stress_current[6]` (compact symmetric layout xx xy xz yy yz
  zz) and sets `materi_ip_stress_current_valid` (not in the local-softvar or
  stress-recovery passes).
- `polynom.cc` — definitions of the two thread-local globals (declared in
  `tochnog.h` / `tochnog-mod.h`, kept in sync).
- `elem.cc` — `elem()`: the slot is invalidated at the start of every
  integration point, and a `-groundflow` listed before `-materi` in
  `group_type` is moved after it, so the groundflow assembly of a point
  always sees the stress of the same point and iteration.
- `database.cc` — record: DOUBLE, length 5, GROUNDFLOW class.
- `check.cc` — requires `groundflow_pressure` and `materi_stress`.

## Implementation details

- Rule measured on the Professional 02-08-2026 (VG-SUCTION-DOF, 2026-12-05,
  pairs of materi + groundflow quad4 in series, k from the head drops):
  per point, `sigv` = last-axis normal component of the point's own materi
  stress (the effective stress), absolute value; independent of the head,
  the elevation, the gravity direction (also without gravity) and the
  `group_type` order. A neighbour group with another stiffness does not
  enter (no nodal smoothing).
- The previous GNU code averaged the nodal stresses of the element, took
  the axis of the largest gravity component and subtracted the head dof
  `pres` (`sig - pres`), which is neither an effective stress (materi stress
  already is one) nor the pore pressure.
- Moving `-materi` before `-groundflow` changes nothing else: the groundflow
  equation reads no other dof that `materi()` overwrites at the point
  (differential on 30 inputs with both types: only `time_calculation`).

## Verification

- `test-2026/groundflow_permeability_vertical_stress1`, `2` and `3` (3D): targets =
  the Professional, 1e-8; both fail on the base binary.

## Hardcoded parameters / pending refactorings

- The tiny-stress threshold `1.e-10` is hardcoded (no user record).
- The thread-local slot is a single point; a third equation that needs the
  stress of the point would read it the same way.
