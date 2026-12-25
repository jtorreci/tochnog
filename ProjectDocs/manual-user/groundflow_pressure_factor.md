# groundflow_pressure_factor

Scales the pore-pressure contribution added to material stress.

**Status:** complete

## Description
Scales the pore-pressure contribution added to material stress. It scales calculated total pressure, not the raw `pres` degree of freedom.

## Syntax
```
groundflow_pressure_factor <factor>
```

## Parameters
| Parameter | Meaning |
|---|---|
| `factor` | Double-precision multiplier for total pore pressure. The default is `1`. This record has no index. |

## Example
```tochnog
echo -no
number_of_space_dimensions 2
materi_velocity
materi_stress
groundflow_velocity
groundflow_pressure
end_initia
node 1 0 0
node 2 1 0
node 3 0 1
node 4 1 1
element 1 -quad4 1 2 3 4
group_type 0 -groundflow -materi
group_groundflow_capacity 0 1
group_groundflow_permeability 0 0.1 0.1
group_materi_elasti_young 0 1
group_materi_memory 0 -updated_linear
bounda_dof 0 -ra 1 3 -ra -velx
bounda_dof 1 -ra 2 4 -ra -velx
bounda_dof 2 -ra 1 2 3 4 -ra -vely
bounda_dof 3 -ra 1 2 -ra -pres
bounda_time 0 0 -1 1 -1
bounda_time 1 0 1 1 1
bounda_time 2 0 0 1 0
bounda_time 3 0 0 1 0
groundflow_consolidation_apply -yes
groundflow_pressure_factor 2
groundflow_total_pressure_limit 1.e10
inertia_apply -yes
mesh -fixed_in_space -fixed_in_space
control_timestep 0 1 1
options_processors 1
end_data
```
The mechanical group receives twice the pore-pressure contribution that it would receive with the default factor.

## Notes
The factor applies to `-groundflow` groups both when the model has a `groundflow_pressure` unknown and in the mechanics-only static-level branch. `group_time_fill` multiplies the same contribution by its filling factor. The record is registered in `db_records.cc`; `materi.cc` `materi_pore_pressure_nodal()` calculates total pressure, and `materi()` applies the factor before adding that pressure to the material stress.

## Differences with the Professional version
None known.
