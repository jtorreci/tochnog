# groundflow_nonsaturated_apply

Globally enables or disables nonsaturated groundflow data.

**Status:** complete

## Description
Globally enables or disables nonsaturated groundflow data. The switch is consulted when a group has van Genuchten parameters; disabling it retains saturated permeability and capacity.

## Syntax
```
groundflow_nonsaturated_apply <switch>
```

## Parameters
| Parameter | Meaning |
|---|---|
| `switch` | `-yes` applies the nonsaturated law and is the default. `-no` uses saturated groundflow behavior. This record has no index. |

## Example
```tochnog
echo -no
number_of_space_dimensions 2
groundflow_pressure
groundflow_saturation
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
group_groundflow_capacity 0 1
group_groundflow_permeability 0 0.1 0.1
group_groundflow_nonsaturated_vangenuchten 0 0.1 1 0.1 1 2
group_porosity 0 0.5
groundflow_density 1
force_gravity 0 -1
groundflow_nonsaturated_apply -no
bounda_dof 0 -ra 1 2 -ra -pres
bounda_dof 1 -ra 5 6 -ra -pres
bounda_time 0 0 0 1 0
bounda_time 1 0 -10 1 -10
control_timestep 0 1 1
options_processors 1
options_stabilization -static
end_data
```
The van Genuchten records are present, but the global `-no` selects saturated behavior for the run.

## Notes
Input checking requires `groundflow_pressure`. Use `control_groundflow_nonsaturated_apply` to override this switch at a control index. The record is registered in `db_records.cc`; `check.cc` `check()` enforces the precondition, and `groundda.cc` `groundflow_data()` reads it before evaluating the van Genuchten law.

## Differences with the Professional version
None known.
