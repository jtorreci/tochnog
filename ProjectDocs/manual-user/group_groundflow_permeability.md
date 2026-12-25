# group_groundflow_permeability

Sets the groundflow permeability of an element group in each space direction.

**Status:** complete

## Description
Sets the permeability coefficient that enters the groundflow equation for the elements of a group. The coefficient is used as the diffusion coefficient of the hydraulic head and in the Darcy velocity `v_i = k_i * dh/dx_i`. One value sets the same permeability in every space direction; one value per space direction (`k1 k2` in 2D, `k1 k2 k3` in 3D) sets a direction-dependent value in the global axes.

The value has the units of Darcy flux per head gradient, where the `pres` dof is the hydraulic head in pressure units. The saturated record can be overridden at points by [group_groundflow_permeability_vertical_stress](group_groundflow_permeability_vertical_stress.md), and it is multiplied by the van Genuchten relative permeability when [group_groundflow_nonsaturated_vangenuchten](group_groundflow_nonsaturated_vangenuchten.md) is active.

The input check requires the `groundflow_pressure` unknown, and `group_type` must exist at the same group index. The record has no built-in default: without it, `general()` sees zero diffusion, and `groundflow()` skips the element unless `group_groundflow_capacity`, `group_groundflow_capacity_nonlinear_method`, or a nonlinear permeability method is present. More values than space directions exceed the record storage length and stop the run with a database length error.

## Syntax
```
group_groundflow_permeability <element_group> <k1> [<k2> [<k3>]]
```
`<element_group>` is the element-group index. `<k1>` is the x value; with one value it is copied to every direction. `<k2>` is the y value and `<k3>` the z value (3D only). Give one value per space direction: in three dimensions a record with two values leaves the third direction undefined.

## Parameters
| Parameter | Meaning |
|---|---|
| `element_group` | Element-group index; must have `group_type` at the same index. |
| `k1` | Double-precision permeability in x, or the isotropic value when it is the only one. |
| `k2` | Optional double-precision permeability in y. |
| `k3` | Optional double-precision permeability in z, three-dimensional models only. |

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
group_groundflow_permeability 0 2 0.5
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
The head rises from 0 at x = 0 to 1 at x = 1. With x permeability 2 the solved `gvelx` is +2, while `gvely` stays 0 because the head has no y gradient.

## Notes
Registered in `db_records.cc` (`db_records_initialize()`) as a double-precision record whose storage length is `number_of_space_dimensions`, with variable input length from 1 to that number, class `GROUNDFLOW`, and `group_type` required at the same index. `groundda.cc` `groundflow_data()` reads it and fills all directions when only one value is given. `general.cc` `general()` uses it for diffusion and the Peclet calculation; `groundfl.cc` `groundflow()` uses it for the Darcy velocity, except at dry integration points where the velocity term is forced to zero. See [groundflow_velocity_sign](groundflow_velocity_sign.md) for the velocity sign.

## Differences with the Professional version
None known for the permeability values. [TRIA6-HRZ](../DIVERGENCES-PROFESSIONAL.md) records a different lumping weight for the velocity of `tria6` elements, which uses this permeability.
