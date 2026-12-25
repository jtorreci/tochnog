# groundflow_phreatic_level

Defines one phreatic level for the model.

**Status:** complete

## Description
Defines one phreatic level for the model. The level supplies hydrostatic pressure for post-processing and static-pressure calculations, and it can constrain the free surface of a groundflow analysis.

## Syntax
```
groundflow_phreatic_level <level>
groundflow_phreatic_level <x0> <y0> [<x1> <y1> ...]
groundflow_phreatic_level <x0> <y0> <z0> [<x1> <y1> <z1> ...]
```

## Parameters
| Parameter | Meaning |
|---|---|
| `level` | One double-precision vertical coordinate for a horizontal level. |
| `x, y, z` | Double-precision table coordinates. Two-dimensional input uses `x y` pairs. Three-dimensional input uses `x y z` triples and requires `groundflow_phreatic_level_n <nx> <ny>`. This record has no index and no default level. |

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
force_gravity 0 -10
groundflow_density 2
groundflow_phreatic_level 0 2.5 1 2.5
post_calcul -groundflow_pressure -total_pressure
control_timestep 0 1 1
options_processors 1
options_stabilization -static
end_data
```
Inspect `pres` and the calculated total pressure. The example uses a horizontal level at `y = 2.5` in two-dimensional table form.

## Notes
For a pressure analysis, `p_total = pres - rho*g_vert*z` and `p_static = rho*g_vert*(level - z)`. The legacy spelling `groundflow_phreaticlevel` is also accepted. `groundflow_phreatic_bounda` controls the free-surface constraint and `groundflow_phreatic_project` selects nearest-point projection in two dimensions. In `check.cc`, `check()` requires at least one of `materi_stress` or `groundflow_pressure`. The record is registered in `db_records.cc`; `groundfl.cc` `groundflow_phreatic_coord()` evaluates the level and the static pressure, and `groundfl.cc` `groundflow_phreatic_apply()` applies the free-surface constraint and projection.

## Differences with the Professional version
[PHREATIC-BOUNDA-NO-POST](../DIVERGENCES-PROFESSIONAL.md) records the total-pressure post-processing difference with `groundflow_phreatic_bounda -no`. [PHREATIC-PROJECT-3D](../DIVERGENCES-PROFESSIONAL.md) records that nearest-point projection is limited to a two-dimensional level line.
