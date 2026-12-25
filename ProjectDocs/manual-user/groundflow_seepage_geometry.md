# groundflow_seepage_geometry

Selects geometric entities where a pressure boundary can close itself when water tends to enter the domain.

**Status:** complete

## Description
Selects a geometric entity of the flow domain as a seepage face. For a node on that entity that is not already listed in `groundflow_seepage_node`, `bounda()` takes the dot product of the nodal `groundflow_velocity` and the entity normal. When that value is below `-groundflow_seepage_eps`, the pressure condition that `bounda_dof` writes on the node is dropped. Outward flow, or inflow below the tolerance, leaves the pressure condition in place. A node listed in `groundflow_seepage_node` bypasses this geometry evaluation and its flow component stays zero. A free exit face can therefore open and close as the solution advances when geometry selection is used.

The test applies only to pressure boundary conditions (`-pres` or `-topres`). It requires the `groundflow_pressure` unknown and runs only when the `groundflow_seepage_eps` record is present; that record switches the seepage test on (see [groundflow_seepage_eps](groundflow_seepage_eps.md)). It also needs the `groundflow_velocity` unknown: when that unknown is absent the velocity component is zero, so a positive tolerance never releases the condition.

The normal is the one produced by `geometry()`. In two dimensions a line has the normal `(-dy, dx)` for the direction from its first point to its second. List the geometry points in the order that makes this normal point out of the material.

## Syntax
```
groundflow_seepage_geometry <index> <geometry_item_name> <geometry_item_index>
```
`<index>` is a non-negative record index; every active index up to the largest one is examined. `<geometry_item_name>` is a geometry keyword with a leading minus sign, for example `-geometry_line`. `<geometry_item_index>` is the index of that geometry record. The record stores two integers: the first value is the negative record number of the geometry keyword.

## Parameters
| Parameter | Meaning |
|---|---|
| `index` | Record index. Every active record index is scanned. |
| `geometry_item_name` | Geometry keyword with a leading minus sign, for example `-geometry_line`, `-geometry_triangle`, or `-geometry_set`. |
| `geometry_item_index` | Integer index of the geometry record. |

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
group_groundflow_permeability 0 0.1 0.1
geometry_line 1 1 0 0 0 1e-5
geometry_line 2 0 1 1 1 1e-5
bounda_dof 0 -geometry_line 1 -pres
bounda_dof 1 -geometry_line 2 -pres
bounda_time 0 0 0 1 1
bounda_time 1 0 1 1 1
groundflow_seepage_eps 0.05
groundflow_seepage_geometry 0 -geometry_line 1
groundflow_total_pressure_limit 1.e10
control_timestep 0 1 2
options_processors 1
options_stabilization -static
end_data
```
The bottom line is the seepage face with its normal pointing down because its points run from right to left. Inspect `pres` on that line: the pressure condition is dropped once the velocity component into the domain falls below `-groundflow_seepage_eps`.

## Notes
Registered in `db_records.cc` (`db_records_initialize()`) as an integer record of length two in class `GROUNDFLOW`, with a normal record index. With no record no geometry is treated as a seepage face. The combination check requires the `groundflow_pressure` unknown. `bounda.cc` `bounda()` reads the record, calls `geometry.cc` `geometry()` for the entity test and normal, and projects the nodal `groundflow_velocity` values stored in `node_dof`.

## Differences with the Professional version
None known.
