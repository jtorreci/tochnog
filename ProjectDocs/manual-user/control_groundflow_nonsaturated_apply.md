# control_groundflow_nonsaturated_apply

Overrides the global nonsaturated-groundflow switch for one control index.

**Status:** complete

## Description
Overrides the global nonsaturated-groundflow switch for one control index. It is consulted when van Genuchten group data are present.

## Syntax
```
control_groundflow_nonsaturated_apply <index> <switch>
```

## Parameters
| Parameter | Meaning |
|---|---|
| `index` | Control index at which the override applies. |
| `switch` | `-yes` applies nonsaturated data; `-no` uses saturated groundflow data. The fallback is `groundflow_nonsaturated_apply`, which defaults to `-yes`. |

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
bounda_dof 0 -ra 1 2 -ra -pres
bounda_dof 1 -ra 5 6 -ra -pres
bounda_time 0 0 0 1 0
bounda_time 1 0 -10 1 -10
control_groundflow_nonsaturated_apply 0 -no
control_timestep 0 1 1
options_processors 1
options_stabilization -static
end_data
```
The van Genuchten data remain in the input, but control index 0 uses the saturated flow law.

## Notes
Input checking requires `groundflow_pressure`. The global record controls other control indices. The record is registered in `db_records.cc`; `check.cc` `check()` enforces the precondition, and `groundda.cc` `groundflow_data()` reads the switches and the van Genuchten parameters.

## Differences with the Professional version
None known.
