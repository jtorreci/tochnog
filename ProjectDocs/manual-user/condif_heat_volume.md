# condif_heat_volume

Adds a distributed heat source to the heat-transfer equation.

**Status:** complete

## Description
Adds a distributed heat source to the heat-transfer equation. The source contributes the volume integral of the source value times the temperature shape functions to the right-hand side.

## Syntax
```
condif_heat_volume <index> <heat>
```

## Parameters
| Parameter | Meaning |
|---|---|
| `index` | Nonnegative record index shared with its restriction and load-factor records. |
| `heat` | Double-precision heat generation per unit volume. |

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
group_condif_capacity 0 0
group_condif_conductivity 0 1
geometry_line 1 0 0 0 1 1e-5
geometry_line 2 1 0 1 1 1e-5
bounda_dof 0 -geometry_line 1 -temp
bounda_time 0 0 0 1 0
condif_heat_volume 0 1
control_timestep 0 1 1
options_inertia -no
options_processors 1
options_stabilization -static
end_data
```
Inspect the nodal `temp` values produced by the uniform volume source.

## Notes
Restrict the source with `_element`, `_element_group`, or `_geometry`; the geometry variant requires every element node to be inside the geometry. `_factor` supplies a spatial polynomial, `_time` a piecewise-linear time factor, and `_sine` sinusoidal factors. `_user -yes` calls the routine `user_condif_heat_volume` in `user.cc`, which receives the index of the `condif_heat_volume` record, the total time, the coordinates of the integration point and the heat value it has to set. The shipped `user_condif_heat_volume()` is a stub that prints `Error: routine user_condif_heat_volume not programmed.` and stops, so a run with `_user -yes` stops until the routine is implemented. `condif_heat_volume_user_parameters` is stored for a user implementation, but no shipped code reads it. `condif_temperature` is required. The record is registered in `db_records.cc`; `condif.cc` `condif()` assembles the source.

## Differences with the Professional version
None known.
