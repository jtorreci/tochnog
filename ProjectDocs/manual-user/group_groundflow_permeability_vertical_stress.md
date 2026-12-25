# group_groundflow_permeability_vertical_stress

Makes the groundflow permeability depend on the vertical effective stress at each integration point.

**Status:** complete

## Description
Adds a stress-dependent permeability law for the elements of a group:
```
kp = a / (|sigv| / sig0)^b
```
The computed value is clamped between `minimum` and `maximum` and assigned to every space direction of the permeability, so the result is isotropic even if `group_groundflow_permeability` has different values per direction. `sigv` is the normal stress component along the last space axis (`sigyy` in 2D, `sigzz` in 3D) of the current integration-point stress from the material model. Tochnog stores effective stress there, so no pore pressure is subtracted, and the chosen axis does not follow `force_gravity`.

Where no current material stress exists (for example in a group without `-materi`), or where `|sigv|` is at most `1.e-10`, the base value from [group_groundflow_permeability](group_groundflow_permeability.md) is kept. The law is evaluated separately at every integration point, which keeps it independent of nodal averaging.

The record requires exactly five values. When it is absent the base permeability applies everywhere. The input check requires the `groundflow_pressure` and `materi_stress` unknowns, and `group_type` must exist at the same group index; a useful model gives the group both `-materi` and `-groundflow`. The law is intended for two- or three-dimensional problems.

## Syntax
```
group_groundflow_permeability_vertical_stress <element_group> <a> <b> <sig0> <minimum> <maximum>
```
`<element_group>` is the element-group index; the five following values are double-precision numbers. Exactly five values are required.

## Parameters
| Parameter | Meaning |
|---|---|
| `element_group` | Element-group index; must have `group_type` at the same index. |
| `a` | Permeability scale, in the same units as `group_groundflow_permeability`. |
| `b` | Exponent applied to the normalized stress ratio. |
| `sig0` | Reference stress; must be nonzero. |
| `minimum` | Lower clamp of the computed permeability (applied first). |
| `maximum` | Upper clamp of the computed permeability (applied second, so it wins if `minimum > maximum`). |

## Example
```tochnog
echo -no
number_of_space_dimensions 2
materi_velocity
materi_stress
groundflow_pressure
end_initia
node 1 0 0
node 2 0 0.001
node 3 1 0
node 4 1 0.001
element 1 -quad4 1 3 2 4
group_type 0 -materi -groundflow
group_materi_elasti_young 0 1000000.0
group_materi_elasti_poisson 0 0.
group_materi_density 0 0.
group_groundflow_capacity 0 1.e-6
group_groundflow_permeability 0 1 1
group_groundflow_permeability_vertical_stress 0 7 2 2 1.e-6 1.e6
bounda_dof 0 1 -pres
bounda_time 0 0 0.1 1e9 0.1
bounda_dof 1 3 -pres
bounda_time 1 0 -0.1 1e9 -0.1
bounda_dof 2 2 -pres
bounda_time 2 0 0.1 1e9 0.1
bounda_dof 3 4 -pres
bounda_time 3 0 -0.1 1e9 -0.1
bounda_dof 4 1 -velx -vely
bounda_time 4 0 0 1e9 0
bounda_dof 5 2 -velx
bounda_time 5 0 0 1e9 0
bounda_dof 6 2 -vely
bounda_time 6 0 -1e-08 1e9 -1e-08
bounda_dof 7 3 -velx -vely
bounda_time 7 0 0 1e9 0
bounda_dof 8 4 -velx
bounda_time 8 0 0 1e9 0
bounda_dof 9 4 -vely
bounda_time 9 0 -1e-08 1e9 -1e-08
control_timestep 0 1 1
control_solver 0 -matrix_iterative_bicg
options_processors 1
end_data
```
The prescribed top velocity compresses the single quad4 and creates a vertical effective stress; with `7 2 2` the permeability follows `7 / (|sigyy| / 2)^2`, clamped by the given bounds. Inspect `pres`; it reflects the stress-dependent permeability.

## Notes
Registered in `db_records.cc` (`db_records_initialize()`) as a double-precision record of fixed length five in class `GROUNDFLOW`, with `group_type` required at the same index. `groundda.cc` `groundflow_data()` reads the five parameters with a fixed-length check, takes the last-axis component of the current point stress stored by `materi.cc` `materi()`, and assembles the clamped law. The input check requires the `groundflow_pressure` and `materi_stress` unknowns.

## Differences with the Professional version
None known.
