# groundflow_seepage_eps

Sets the inward-flow tolerance for seepage boundaries.

**Status:** complete

## Description
Sets the inward-flow tolerance for seepage boundaries. Its presence also activates the seepage test for selected seepage nodes or geometries.

## Syntax
```
groundflow_seepage_eps <eps>
```

## Parameters
| Parameter | Meaning |
|---|---|
| `eps` | Required double-precision tolerance on the outward groundflow velocity dotted with the outward geometry normal. No default applies: the seepage test runs only when this record is present. This record has no index. |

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
geometry_line 1 0 0 1 0 0
geometry_line 2 0 1 0 0 1e-5
bounda_dof 0 -geometry_line 1 -pres
bounda_dof 1 -geometry_line 2 -pres
bounda_time 0 0 0 1 0
bounda_time 1 0 1 1 1
groundflow_seepage_eps 0.05
groundflow_seepage_geometry 0 -geometry_line 1
groundflow_total_pressure_limit 1.e10
control_timestep 0 1 1
options_processors 1
options_stabilization -static
end_data
```
The bottom geometry is a seepage boundary. Its pressure constraint is removed when the flow component is less than `-0.05`.

## Notes
Select the boundary with `groundflow_seepage_geometry`, or list individual candidates with `groundflow_seepage_node`. A node already in that node list bypasses geometry evaluation; its flow component remains zero, so a positive `eps` does not release its pressure condition. For geometry selection, the normal must point out of the material. Inward flow sufficiently below `-eps` closes the pressure boundary; other flow states leave it prescribed. The record is registered in `db_records.cc`; `bounda.cc` applies the test while assigning pressure boundary conditions.

## Differences with the Professional version
None known.
