# control_groundflow_consolidation_apply

Overrides the global consolidation switch for one control index.

**Status:** complete

## Description
Overrides the global consolidation switch for one control index. It controls whether the material-divergence term enters the groundflow equation during that control step.

## Syntax
```
control_groundflow_consolidation_apply <index> <switch>
```

## Parameters
| Parameter | Meaning |
|---|---|
| `index` | Control index at which the override applies. |
| `switch` | `-yes` includes the consolidation term; `-no` omits it. The global `groundflow_consolidation_apply` value is the fallback and defaults to `-no`. |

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
control_groundflow_consolidation_apply 0 -no
inertia_apply -yes
mesh -fixed_in_space -fixed_in_space
control_timestep 0 1 1
options_processors 1
end_data
```
The model runs a coupled mechanical and groundflow step with consolidation disabled at control index 0.

## Notes
Input checking requires `groundflow_pressure`. Use `group_groundflow_consolidation_apply` for the remaining group-level filter. The record is registered in `db_records.cc`; `check.cc` `check()` enforces the precondition, and `groundfl.cc` `groundflow()` applies the control and global switches.

## Differences with the Professional version
None known.
