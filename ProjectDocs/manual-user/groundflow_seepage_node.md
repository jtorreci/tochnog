# groundflow_seepage_node

Selects individual nodes for the seepage test.

**Status:** partial: the node list is read, but the flow-direction test is only evaluated for geometry-selected seepage faces

## Description
Selects nodes that should take part in the seepage check. The record is read in `bounda()` at index 0 and marks every listed node as a seepage candidate. However, the computation of the geometry normal and of the velocity component into the domain is performed only inside the branch that matches a `groundflow_seepage_geometry` entity. A node selected through this record alone therefore keeps its pressure condition for a positive `groundflow_seepage_eps`, because the tested flow component stays zero. The record parses and passes the input checks, but it does not close a boundary by itself in the present code.

The seepage block itself is entered only when the `groundflow_seepage_eps` record is present and a pressure condition is placed on the `pres` dof. The seepage test also requires the `groundflow_pressure` unknown.

## Syntax
```
groundflow_seepage_node <index> <node_1> <node_2> ...
```
`<index>` is the record index and must be `0`: `bounda.cc` reads only index 0, so records stored at other indices are ignored. `<node_1>`, `<node_2>`, ... are integer node numbers.

## Parameters
| Parameter | Meaning |
|---|---|
| `index` | Record index; only `0` is read. |
| `node_1 ...` | Integer node numbers selected as seepage candidates. |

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
group_groundflow_permeability 0 0.1 0.1
geometry_line 1 0 0 1 0 1e-5
geometry_line 2 0 1 1 1 1e-5
bounda_dof 0 -geometry_line 1 -pres
bounda_dof 1 -geometry_line 2 -pres
bounda_time 0 0 0 1 0
bounda_time 1 0 1 1 1
groundflow_seepage_eps 0.05
groundflow_seepage_node 0 1 2
control_timestep 0 1 1
options_processors 1
options_stabilization -static
end_data
```
The input defines nodes 1 and 2 as seepage candidates below a pressure boundary. It runs, and the pressure condition on those nodes stays imposed in the current implementation.

## Notes
Registered in `db_records.cc` (`db_records_initialize()`) as an integer record with length `DATA_ITEM_SIZE` (190) and variable length, so it holds one index and up to 190 node numbers. It is indexed in the database even though the reader in `bounda.cc` `bounda()` only reads index 0. With no record no node is selected. The input check requires the `groundflow_pressure` unknown. The seepage switch and tolerance come from `groundflow_seepage_eps`. See [groundflow_seepage_geometry](groundflow_seepage_geometry.md).

## Differences with the Professional version
None known.
