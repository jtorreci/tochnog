# group_condif_conductivity

Sets the heat conductivity of an element group for the convection-diffusion temperature equation.

**Status:** complete

## Description
Sets the thermal conductivity for the elements of a group in the `condif_temperature` equation. One value makes the conductivity isotropic. One value per space direction makes a diagonal tensor in the global axes, so the heat flux is `q_i = -k_i dT/dx_i`. The anisotropy has no off-diagonal terms and does not rotate with the material.

The input check requires the `condif_temperature` unknown. `group_type` must exist at the same group index. If the record is absent, the conductivity used is 0 in every direction.

## Syntax
```
group_condif_conductivity <element_group> <k1> [<k2> [<k3>]]
```
`<element_group>` is the element-group index. `<k1>` is the conductivity in the x direction. In two dimensions `<k2>` is the y conductivity; in three dimensions `<k3>` is the z conductivity. One value is copied to all directions. More values than the number of space dimensions exceed the record storage length and stop the run with a database length error; two or more values but fewer than the number of space dimensions leave the remaining directions at zero.

## Parameters
| Parameter | Meaning |
|---|---|
| `element_group` | Element-group index; must have `group_type` at the same index. |
| `k1` | Double-precision conductivity in x, or the isotropic value when it is the only value. |
| `k2` | Optional double-precision conductivity in y. |
| `k3` | Optional double-precision conductivity in z, three-dimensional models only. |

## Example
```tochnog
echo -no
number_of_space_dimensions 2
condif_temperature
end_initia
node 1 0 0
node 2 1 0
node 3 0 1
node 4 1 1
element 1 -quad4 1 2 3 4
group_type 0 -condif
group_condif_density 0 1
group_condif_capacity 0 1
group_condif_conductivity 0 1 0.1
geometry_line 1 0 0 0 1 1e-5
geometry_line 2 1 0 1 1 1e-5
bounda_dof 0 -geometry_line 1 -temp
bounda_time 0 0 0 1 0
bounda_dof 1 -geometry_line 2 -temp
bounda_time 1 0 1 1 1
control_timestep 0 1 1
options_processors 1
options_stabilization -static
end_data
```
The temperature is fixed to 0 at x = 0 and 1 at x = 1, so the steady solution is linear in x with flux 1 (the x conductivity). The y conductivity 0.1 does not change it.

## Notes
Registered in `db_records.cc` (`db_records_initialize()`) as a double-precision record whose storage length is `number_of_space_dimensions`, with variable input length 1 to that number, class `CONDIF`, and `group_type` required at the same index. `condif.cc` `condif_conductivity_get()` zeroes the direction buffer, reads the record, and copies a single value to all directions. `general.cc` `general()` uses it for diffusion and conduction; `elem.cc` `elem()` uses it for the temperature flux. The input check requires the `condif_temperature` unknown.

Because the tensor is diagonal in the global axes, a layered material with oblique layers cannot yet be described exactly.

## Differences with the Professional version
- [CONDIF-DATA-DEFAULT](../DIVERGENCES-PROFESSIONAL.md): a `-condif` group without any `group_condif_*` record runs here with default values; the Professional stops with a missing-data error for the group.
- The row `C29` in [DIVERGENCES-PROFESSIONAL.md](../DIVERGENCES-PROFESSIONAL.md): with several values per direction this program applies each value as the conductivity of its own direction. The Professional accepts the same count but uses only the first value for every direction. A single value gives the same result in both programs.
