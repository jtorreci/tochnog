# groundflow_velocity_sign

The groundflow velocity equals the permeability times the positive hydraulic-head gradient.

**Status:** complete

## Description
This page describes a sign convention. It is not an input record: no record named `groundflow_velocity_sign` exists. Once the `groundflow_velocity` unknown is declared in the initialization part, the solver sets each component to `v_i = k_i * dh/dx_i`, with `k_i` from `group_groundflow_permeability`, optionally replaced by `group_groundflow_permeability_vertical_stress` and multiplied by the van Genuchten relative permeability when the non-saturated law applies. Here `h` is the hydraulic head solved in the `pres` dof. The sign is positive: a head that increases in +x produces a velocity in +x.

The sign matters when groundflow is coupled with heat transport (`-groundflow -condif`). The temperature equation convects with this velocity, so an inverted sign would put the upwind value on the wrong side. The velocity is updated implicitly in `groundflow()` from its old nodal value. At points where the capped total pressure reaches `groundflow_total_pressure_limit`, the velocity is driven to zero; see [groundflow_total_pressure_limit](groundflow_total_pressure_limit.md).

## Syntax
There is no `groundflow_velocity_sign` input line. The behavior is enabled by listing the velocity unknown in the initialization part:
```
groundflow_velocity
```

## Parameters
None. The magnitude comes from `group_groundflow_permeability`, `group_groundflow_permeability_vertical_stress` when that law replaces it, and `group_groundflow_nonsaturated_vangenuchten` when active, together with the head gradient between the nodes.

## Example
```tochnog
echo -no
number_of_space_dimensions 2
groundflow_velocity
groundflow_pressure
end_initia
node 1 0 0
node 2 1 0
node 3 0 1
node 4 1 1
element 1 -quad4 1 2 3 4
group_type 0 -groundflow
group_groundflow_capacity 0 1
group_groundflow_permeability 0 2 2
groundflow_total_pressure_limit 1.e10
geometry_line 1 0 0 0 1 1e-5
geometry_line 2 1 0 1 1 1e-5
bounda_dof 0 -geometry_line 1 -pres
bounda_time 0 0 0 1 0
bounda_dof 1 -geometry_line 2 -pres
bounda_time 1 0 1 1 1
control_timestep 0 1 1
options_processors 1
options_stabilization -static
end_data
```
The head rises from 0 at x = 0 to 1 at x = 1 and the permeability is 2, so the solved `gvelx` is +2.

## Notes
No record exists for this convention: `db_records.cc` has no entry named `groundflow_velocity_sign`. The behavior is implemented in `groundfl.cc` `groundflow()`, where the velocity equation is driven by `permeability * head gradient` (or zero in dry points), and the unknown is enabled in the initialization parser of `input.cc`. A single permeability value fills every space direction (`groundda.cc` `groundflow_data()`).

## Differences with the Professional version
None known.

## History
The velocity sign was restored to the positive head-gradient convention so that coupled heat transport uses the same upwind direction as the Professional. The datum of the `pres` dof was also aligned with the Professional: the dof holds the hydraulic head in pressure units, not the pore pressure itself.
