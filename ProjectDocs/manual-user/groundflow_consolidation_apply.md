# groundflow_consolidation_apply

Controls inclusion of the material-divergence term in the groundflow equation.

**Status:** complete

## Description
Controls inclusion of the material-divergence term in the groundflow equation. Enable it for coupled consolidation analyses in which deformation of the solid skeleton changes pore pressure.

## Syntax
```
groundflow_consolidation_apply <switch>
```

## Parameters
| Parameter | Meaning |
|---|---|
| `switch` | `-yes` includes the consolidation term. `-no` omits it and is the default. This record has no index. |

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
inertia_apply -yes
mesh -fixed_in_space -fixed_in_space
control_timestep 0 1 1
options_processors 1
end_data
```
The example performs one coupled consolidation step; inspect `pres` and the mechanical dofs.

## Notes
Input checking requires `groundflow_pressure`. The control-index record overrides this global value, and the group record can suppress the term for a group. In transient consolidation, `inertia_apply -yes` activates the capacity storage term. The record is registered in `db_records.cc`; `check.cc` `check()` enforces the precondition, and `groundfl.cc` `groundflow()` applies it.

## Differences with the Professional version
[K24](../DIVERGENCES-PROFESSIONAL.md) records the separate `solver_matrix_symmetric` difference for coupled consolidation matrices.

## See also
[control_groundflow_consolidation_apply](control_groundflow_consolidation_apply.md)

[group_groundflow_consolidation_apply](group_groundflow_consolidation_apply.md)
