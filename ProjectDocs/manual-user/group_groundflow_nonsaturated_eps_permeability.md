# group_groundflow_nonsaturated_eps_permeability

Sets the lowest relative permeability allowed by the non-saturated van Genuchten law.

**Status:** complete

## Description
Sets the floor for the relative permeability factor in the non-saturated groundflow law. In the van Genuchten model the saturated permeability is scaled by `krel(S)` at suction points; if the computed `krel` falls below this floor, the floor is used instead. This prevents an almost impermeable soil at strong suction.

The value is read whenever the group has `group_groundflow_nonsaturated_vangenuchten` and the non-saturated law is active (`groundflow_nonsaturated_apply`, default `-yes`, with the per-control override). The floor itself applies only at points in suction where the water weight `density * |gravity|` is positive: there the relative permeability is clamped at zero first and then raised to the floor. A value of `0` removes the floor (any value at or below zero has the same effect).

The default is `1.e-4`. `group_type` must exist at the same group index, and the input check requires the `groundflow_pressure` unknown.

## Syntax
```
group_groundflow_nonsaturated_eps_permeability <element_group> <eps>
```
`<element_group>` is the element-group index. `<eps>` is a double-precision minimum relative permeability factor.

## Parameters
| Parameter | Meaning |
|---|---|
| `element_group` | Element-group index; must have `group_type` at the same index. |
| `eps` | Minimum relative permeability factor. Default `1.e-4` when the record is absent. |

## Example
```tochnog
echo -no
number_of_space_dimensions 2
groundflow_pressure
groundflow_saturation
end_initia
bounda_dof 0 -ra 1 6 -ra -pres
bounda_time 0 0 -20 100 -20
control_timestep 0 1 1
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
group_groundflow_nonsaturated_eps_permeability 0 1.e-4
group_porosity 0 0.5
groundflow_density 2
force_gravity 0 -10
options_processors 1
options_stabilization -static
end_data
```
The uniform head -20 and the water weight create suction toward the top of the column. The example sets the floor explicitly to its default value. Inspect `gsat` for the saturation profile; this example does not demonstrate a case where the Mualem factor falls below the floor.

## Notes
Registered in `db_records.cc` (`db_records_initialize()`) as a double-precision record of length one in class `GROUNDFLOW`, with `group_type` required at the same index. `groundda.cc` `groundflow_data()` starts with the local default `1.e-4`, reads the record only inside the active van Genuchten branch, and applies the floor after clamping the Mualem factor at zero. The porosity for the non-saturated capacity term comes from `group_groundflow_porosity` (also accepted as `group_porosity`).

## Differences with the Professional version
None known for this floor; both programs use `1.e-4` when the record is absent. The relative-permeability law itself differs as described in [VG-KREL](../DIVERGENCES-PROFESSIONAL.md).
