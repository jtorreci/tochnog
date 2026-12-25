# groundflow_flux_edge_normal

Prescribes a distributed water flux on selected element edges.

**Status:** complete

## Description
Prescribes a distributed water flux on selected element edges. The edge flux is integrated into equivalent loads on `groundflow_pressure` degrees of freedom.

## Syntax
```
groundflow_flux_edge_normal <index> <flux>
```

## Parameters
| Parameter | Meaning |
|---|---|
| `index` | Nonnegative record index shared with its selection and load-factor records. |
| `flux` | Double-precision water flux per unit edge area. |

## Example
```tochnog
echo -no
number_of_space_dimensions 2
groundflow_pressure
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
geometry_line 2 1 0 1 1 1e-5
groundflow_flux_edge_normal 0 0.1
groundflow_flux_edge_normal_geometry 0 -geometry_line 2
control_timestep 0 1 1
options_processors 1
options_stabilization -static
end_data
```
Inspect `pres`; the injected edge flux and the prescribed pressure on the opposite edge determine the steady hydraulic gradient.

## Notes
Use `_geometry`, `_element`, `_element_group`, `_element_side`, `_node`, and `_element_node` to select edges. The `groundflow_flux_edge_normal_geometry` record is required: without it the run stops with a database error naming that record. The `_element`, `_element_group` and `_element_side` records narrow that selection, and `_node` and `_element_node` list the nodes of the selected edges. An edge contributes only when all of its nodes are listed. `_factor`, `_time`, `_sine`, and `_element_node_factor` scale the flux. `groundflow_pressure` is required. The record is registered in `db_records.cc`; `area.cc` `area()` assembles the edge load.

## Differences with the Professional version
[GROUNDFLOW-FLUX-EDGE-DTIME](../DIVERGENCES-PROFESSIONAL.md) records that the Professional scales this distributed flux by the last time step, whereas GNU Tochnog does not.
