# control_groundflow_seepage_apply

Declares a per-control-index seepage switch, but the present solver only validates and stores it.

**Status:** partial: the switch is parsed but not consumed by the seepage algorithm

## Description
Declares a per-control-index seepage switch, but the present solver only validates and stores it. The seepage implementation does not read the value, so changing it does not enable or disable seepage faces.

## Syntax
```
control_groundflow_seepage_apply <index> <switch>
```

## Parameters
| Parameter | Meaning |
|---|---|
| `index` | Control index associated with the stored switch. |
| `switch` | `-yes` or `-no`. There is no behavioral default because the record is not consumed by the seepage algorithm. |

## Example
```tochnog
echo -no
number_of_space_dimensions 2
groundflow_pressure
end_initia
node 1 0 0
node 2 1 0
node 3 0 1
node 4 1 1
element 1 -quad4 1 2 3 4
group_type 0 -groundflow
group_groundflow_capacity 0 1
group_groundflow_permeability 0 1 1
geometry_line 1 0 0 0 1 1e-5
bounda_dof 0 -geometry_line 1 -pres
bounda_time 0 0 0 1 0
control_groundflow_seepage_apply 0 -no
control_timestep 0 1 1
options_processors 1
options_stabilization -static
end_data
```
The input parses and runs. The `-no` value does not alter the seepage calculation in the current implementation.

## Notes
A groundflow pressure analysis is required by the input checks. Do not rely on this record until `bounda.cc` reads it. Registration is in `db_records.cc`; no seepage reader currently exists.

## Differences with the Professional version
None known.
