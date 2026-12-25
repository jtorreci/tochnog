# group_groundflow_total_pressure_tension

Raises the pore pressure on the soil skeleton to a static water pressure in cracked elements.

**Status:** complete

## Description
Controls a static water-pressure lower bound for the pore pressure that acts on the material skeleton. For each integration point of a `-materi -groundflow` group, the code takes the largest principal value of the plastic strain tensor in the `materi_strain_plasti` dof. If that value is strictly greater than `plastic_tension_minimum`, the code forms the static pressure of a water surface at `water_height`:
```
p_static = g_vert * density * (water_height - z)
```
Here `density` is `groundflow_density` and `z` the coordinate along the last space axis. If the absolute value of `p_static` is larger than the absolute value of the groundflow pore pressure at that point, `p_static` replaces the pressure added to the material stress. This keeps a realistic water pressure in tensile cracks. The `pres` dof of the groundflow equation is not changed by this record.

Only groups that carry `-groundflow` in `group_type` and are evaluated by `materi()` can apply the correction; when the record is absent no replacement is made. The input check requires the `groundflow_pressure` and `materi_strain_plasti` unknowns, and `group_type` must exist at the same group index. If `groundflow_density` is absent its value is zero, so the static pressure is zero and no replacement occurs. The record takes exactly two values.

## Syntax
```
group_groundflow_total_pressure_tension <element_group> <plastic_tension_minimum> <water_height>
```
`<element_group>` is the element-group index. `<plastic_tension_minimum>` and `<water_height>` are double-precision values. Exactly two values are required.

## Parameters
| Parameter | Meaning |
|---|---|
| `element_group` | Element-group index; must have `group_type` at the same index. |
| `plastic_tension_minimum` | Threshold of the largest principal plastic strain; the correction is active only when the largest value is strictly greater than this number. |
| `water_height` | Coordinate of the water surface along the last space axis; the static pressure is `g_vert * density * (water_height - z)`. |

## Example
```tochnog
echo -no
number_of_space_dimensions 2
materi_velocity
materi_stress
materi_strain_plasti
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
group_groundflow_total_pressure_tension 0 0.001 5
groundflow_density 1
force_gravity 0 -1
bounda_dof 0 1 -pres
bounda_time 0 0 0 1 0
bounda_dof 1 2 -pres
bounda_time 1 0 0 1 0
bounda_dof 2 3 -pres
bounda_time 2 0 0 1 0
bounda_dof 3 4 -pres
bounda_time 3 0 0 1 0
bounda_dof 4 1 -velx -vely
bounda_time 4 0 0 1 0
bounda_dof 5 2 -velx
bounda_time 5 0 0 1 0
bounda_dof 6 2 -vely
bounda_time 6 0 -1e-08 1 -1e-08
bounda_dof 7 3 -velx -vely
bounda_time 7 0 0 1 0
bounda_dof 8 4 -velx
bounda_time 8 0 0 1 0
bounda_dof 9 4 -vely
bounda_time 9 0 -1e-08 1 -1e-08
control_timestep 0 1 1
control_solver 0 -matrix_iterative_bicg
options_processors 1
end_data
```
The record is active for group 0 with threshold 0.001 and water surface at `y = 5`. When the plastic strain principal value exceeds the threshold, the skeleton pressure is raised to the static value if that value is larger in magnitude; inspect the material stress and `pres`.

## Notes
Registered in `db_records.cc` (`db_records_initialize()`) as a double-precision record of fixed length two in class `GROUNDFLOW`, with `group_type` required at the same index. `materi.cc` `materi()` reads the record and computes the principal values of the `materi_strain_plasti` tensor directly; no `post_calcul -prival` output is needed. The pore pressure from `groundflow_phreatic_coord()` is obtained at the element nodes through `materi_pore_pressure_nodal()`, and the replacement happens before the groundflow pressure factor and the group filling factor are applied. The input check requires the `groundflow_pressure` and `materi_strain_plasti` unknowns.

## Differences with the Professional version
None known.
