# group_groundflow_permeability_vertical_stress

## Description

Stress-dependent permeability for ground water flow. The permeability
coefficient depends on the vertical effective stress `sigv`:

```
kp = a / (sigv / sig0)^b
```

where `a`, `b` and `sig0` are user parameters. The result is clamped to the
given `minimum` and `maximum` values. `sigv` is the vertical EFFECTIVE stress
at the integration point: the normal component along the last axis (`sigyy`
in 2D, `sigzz` in 3D) of the `materi_stress` of that point, taken in absolute
value. In Tochnog `materi_stress` already is the effective stress, so no pore
pressure is subtracted. The axis does not follow `force_gravity`.

This record is used in combination with `group_groundflow_permeability`:
the base permeability is used where the vertical stress is extremely small
(avoiding division by zero); everywhere else the stress-dependent law above
is used.

Only intended for 2D or 3D problems.

Requires `groundflow_pressure`, `materi_stress` and
`group_groundflow_permeability`, and an element group with both the
`-materi` and the `-groundflow` type (in any order): a point without a
materi stress keeps `group_groundflow_permeability`.

## Usage

```
group_groundflow_permeability <element_group>  kx [ky [kz]]
group_groundflow_permeability_vertical_stress <element_group>
                        a b sig0 minimum maximum
```

## Parameters

| Parameter | Meaning |
|-----------|---------|
| `a` | Permeability scale (same units as the base permeability). |
| `b` | Stress exponent of the law. |
| `sig0` | Reference stress. |
| `minimum` | Lower clamp of the computed permeability. |
| `maximum` | Upper clamp of the computed permeability. |

## Example

```
groundflow_pressure
materi_stress
...
group_type 0  -materi -groundflow
group_groundflow_permeability 0  0.1 0.1
group_groundflow_permeability_vertical_stress 0
                        0.1   (a)
                        1.0   (b)
                        100.  (sig0)
                        0.01  (minimum)
                        1.0   (maximum)
```

## Notes

- The law is evaluated at every integration point with the stress of that
  point; the element conductance is the integral of the point values.
- If `|sigv|` is below 1e-10 (no stress yet, or no `-materi` type), the base
  `group_groundflow_permeability` value is kept.
- Examples: `validation-suite/test-2026/groundflow_permeability_vertical_stress1.dat`
  (`7 2 2`, gravity along -x: still `sigyy`; uniform and varying stress)
  and `groundflow_permeability_vertical_stress2.dat` (stiffer neighbour
  group: the element's own point stress, not the nodal average) and
  `groundflow_permeability_vertical_stress3.dat` (3D: `sigzz`, gravity
  along -y).

## Differences with the Professional version

- None known: the rule above was measured on the Professional 02-08-2026
  (VG-SUCTION-DOF, 2026-12-05) and both tests reproduce it to 1e-10.
