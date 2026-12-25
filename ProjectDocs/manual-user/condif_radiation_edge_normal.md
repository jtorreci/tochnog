# condif_radiation_edge_normal

Applies a nonlinear radiation boundary to selected element edges.

**Status:** complete

## Description
Applies a nonlinear radiation boundary to selected element edges. The heat flux is `alpha_r (Tr^4 - T^4)` per unit area, with absolute temperatures.

## Syntax
```
condif_radiation_edge_normal <index> <alpha_r> <Tr>
```

## Parameters
| Parameter | Meaning |
|---|---|
| `index` | Nonnegative record index shared with its selection records. |
| `alpha_r` | Double-precision radiation coefficient, including emissivity and the Stefan-Boltzmann constant as appropriate. |
| `Tr` | Double-precision absolute environment radiation temperature. |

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
condif_radiation_edge_normal 0 1 1
condif_radiation_edge_normal_geometry 0 -geometry_line 2
control_timestep 0 1 1
control_timestep_iterations 0 10
options_inertia -no
options_processors 1
options_stabilization -static
end_data
```
Inspect the nodal `temp` values after the nonlinear iterations converge.

## Notes
Use the same edge selectors as `condif_convection_edge_normal`: the `condif_radiation_edge_normal_geometry` record is required. The `_element` and `_element_group` records narrow the selected elements normally. The `_element_side` record is read as `<element> <side>` pairs, but `area.cc` compares only the element number and ignores the side number. An edge contributes only when all of its nodes are listed in the `_node` or `_element_node` record. Use absolute temperatures consistently. `control_timestep_iterations` must provide enough iterations for the nonlinear boundary. `condif_temperature` is required in a two- or three-dimensional model. The record is registered in `db_records.cc`; `area.cc` `area()` evaluates the radiation flux and tangent.

## Differences with the Professional version
None known.
