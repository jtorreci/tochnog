# groundflow_pressure_gradient

Declares vector degrees of freedom for the hydraulic-head gradient in the initialization part.

**Status:** partial: gradient dofs are created but no calculation routine fills them

## Description
Declares vector degrees of freedom for the hydraulic-head gradient in the initialization part. The names are `pres_gradx`, `pres_grady`, and, in three dimensions, `pres_gradz`.

## Syntax
```
groundflow_pressure_gradient
```

## Parameters
None.

## Example
```tochnog
echo -no
number_of_space_dimensions 2
groundflow_pressure
groundflow_pressure_gradient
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

control_timestep 0 1 1
options_processors 1
options_stabilization -static
end_data
```
The input initializes the gradient dofs alongside `groundflow_pressure`. In the current implementation their stored values remain zero.

## Notes
Place this record between `groundflow_pressure` and `end_initia`. The intended components are the Cartesian derivatives of the hydraulic head. `input.cc` creates the dofs and `db_records.cc` generates their names, but no current element routine recovers values into them.

## Differences with the Professional version
None known.
