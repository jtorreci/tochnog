# groundflow_pressure_atmospheric

Sets the upper limit for static pressure calculated from phreatic levels or static-pressure-height regions.

**Status:** GNU extension

## Description
Sets the upper limit for static pressure calculated by `groundflow_phreatic_coord()` from single or multiple phreatic levels, or from `post_calcul_static_pressure_height` regions. It clips static pressure; it does not subtract atmospheric pressure from the value.

## Syntax
```
groundflow_pressure_atmospheric <pressure>
```

## Parameters
| Parameter | Meaning |
|---|---|
| `pressure` | Double-precision upper cap on static pressure. The default is `0`. This record has no index. |

## Example
```tochnog
echo -no
number_of_space_dimensions 2
groundflow_pressure
groundflow_velocity
end_initia
node 1 0 0
node 2 1 0
node 3 0 1
node 4 1 1
node 5 0 2
node 6 1 2
element 1 -quad4 1 2 3 4
element 2 -quad4 3 4 5 6
group_type 0 -groundflow
group_groundflow_permeability 0 0.1 0.1
force_gravity 0 -1
groundflow_density 1
groundflow_phreatic_level_multiple 0 1
groundflow_phreatic_level_multiple_element_group 0 0
groundflow_phreatic_level_multiple_static 0 -yes
groundflow_pressure_atmospheric 0.5
control_timestep 0 1 1
options_processors 1
options_stabilization -static
end_data
```
The static pressure at the lower nodes remains compressive. Suction above the level is capped at `0.5` instead of the default `0`.

## Notes
This cap does not replace `groundflow_total_pressure_limit`, which separately caps calculated total pressure. `bounda_water` computes hydrostatic pressure directly and does not use this static-pressure cap. The input check requires the `groundflow_pressure` unknown. The record is registered in `db_records.cc`; `groundfl.cc` `groundflow_phreatic_coord()` applies it.

## Differences with the Professional version
This is a GNU extension retained for compatibility: the Professional ignores the record. See the row `K16` in [DIVERGENCES-PROFESSIONAL.md](../DIVERGENCES-PROFESSIONAL.md).
