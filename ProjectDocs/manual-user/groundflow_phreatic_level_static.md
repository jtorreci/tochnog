# groundflow_phreatic_level_static

Uses the single phreatic level as a hydrostatic pressure field without solving a pressure unknown.

**Status:** complete

## Description
Uses the single phreatic level as a hydrostatic pressure field without solving a pressure unknown. It is useful for initial effective-stress and wet/dry-density calculations.

## Syntax
```
groundflow_phreatic_level_static <switch>
```

## Parameters
| Parameter | Meaning |
|---|---|
| `switch` | `-yes` uses the static pressure from `groundflow_phreatic_level` when no `groundflow_pressure` unknown exists. `-no` is the default. This record has no index. |

## Example
```tochnog
echo -no
number_of_space_dimensions 2
materi_velocity
materi_displacement
materi_stress
end_initia
node 1 0 0
node 2 1 0
node 3 0 1
node 4 1 1
element 1 -quad4 1 2 3 4
group_type 0 -materi -groundflow
group_materi_elasti_young 0 1000
group_materi_elasti_poisson 0 0.2
group_materi_memory 0 -total_linear
bounda_dof 0 -ra 1 2 3 4 -ra -velx -vely
bounda_time 0 0 0 1 0
force_gravity 0 -1
groundflow_density 1
groundflow_phreatic_level 0.5
groundflow_phreatic_level_static -yes
post_calcul -groundflow_pressure -total_pressure
control_timestep 0 1 1
options_processors 1
end_data
```
Inspect the calculated total pressure. It follows the hydrostatic level at `y = 0.5` in the fixed mechanical element.

## Notes
When `groundflow_pressure` exists, the normal pressure calculation determines total pressure and this switch does not replace it. `groundflow_density` and the vertical component of `force_gravity` determine the hydrostatic gradient. The atmospheric cap limits static pressure, while the total-pressure limit is applied separately. The record is registered in `db_records.cc`; `groundfl.cc` `groundflow_phreatic_coord()` and `materi.cc` apply the resulting pressure.

## Differences with the Professional version
The Professional applies the static pore pressure to the skeleton only when `post_calcul -groundflow_pressure -total_pressure` is in the input; GNU Tochnog applies it independently. See the rows `C10` and `TOTPRES` in [DIVERGENCES-PROFESSIONAL.md](../DIVERGENCES-PROFESSIONAL.md).
