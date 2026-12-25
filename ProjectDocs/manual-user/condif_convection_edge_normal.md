# condif_convection_edge_normal

Applies a convection boundary to selected element edges.

**Status:** complete

## Description
Applies a convection boundary to selected element edges. The heat flux is `h (Tenv - T)` per unit area, where `T` is the edge temperature.

## Syntax
```
condif_convection_edge_normal <index> <h> <Tenv>
```

## Parameters
| Parameter | Meaning |
|---|---|
| `index` | Nonnegative record index. Companion selection records use the same index. |
| `h` | Double-precision convection coefficient in heat-flux units per temperature difference. |
| `Tenv` | Double-precision environment temperature. |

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
condif_convection_edge_normal 0 1 1
condif_convection_edge_normal_geometry 0 -geometry_line 2
control_timestep 0 1 1
options_inertia -no
options_processors 1
options_stabilization -static
end_data
```
Inspect the nodal `temp` values. The right edge approaches the steady convection solution.

## Notes
The `condif_convection_edge_normal_geometry` record is required: without it the run stops with a database error naming that record. The `_element` and `_element_group` records narrow that selection normally. The `_element_side` record is read as `<element> <side>` pairs, but `area.cc` compares only the element number and ignores the side number. The `_node` and `_element_node` records list the nodes of the selected edges; an edge contributes only when all of its nodes are listed, so a partial node list selects nothing. `condif_temperature` is required, and the model must be two- or three-dimensional. The record is registered in `db_records.cc`; `area.cc` `area()` assembles the flux and its tangent contribution.

## Differences with the Professional version
None known.
