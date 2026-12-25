# edge_node_restriction

The `_node` and `_element_node` records that restrict an edge load or edge flux to the element sides whose nodes are all listed.

**Status:** complete

## Description

The edge load and edge flux families each have restriction records with the same index as the load record.
The two node restrictions are `_node` and `_element_node`. They select element sides, not single nodes: a side
receives the load only when all its nodes are in the list. For `_element_node` the element must match and all
local nodes of the side must be listed. The rule of the geometry records is the same: an edge takes the load
only when the whole edge lies inside the selected geometry.

The families and their node restriction records are:

| Family | Node restriction records |
|---|---|
| `condif_heat_edge_normal` | `condif_heat_edge_normal_node`, `condif_heat_edge_normal_element_node` |
| `condif_convection_edge_normal`, `condif_radiation_edge_normal` | `..._node`, `..._element_node` |
| `groundflow_flux_edge_normal` | `groundflow_flux_edge_normal_node`, `groundflow_flux_edge_normal_element_node` |
| `force_element_edge`, `force_element_edge_normal`, `force_element_edge_water`, `force_element_edge_projected` | `..._node`, `..._element_node` |
| `support_edge_normal` | `support_edge_normal_node`, `support_edge_normal_element_node` |

The Professional names `force_edge`, `force_edge_normal`, `force_edge_water` and `force_edge_projected` are
accepted as aliases of the `force_element_edge*` records; see `db_number()` in `database.cc`.

A restriction record needs the load record of its family at the same index (`data_required` in
`db_records.cc`). Without a node restriction and without an element restriction the load applies to every side
that lies inside the geometry of the load record.

The check runs in `area()` in `area.cc` through the helper `side_node_restriction_ok()`.

## Syntax

```
condif_heat_edge_normal            index  q
condif_heat_edge_normal_geometry   index  -geometry_name geometry_index
condif_heat_edge_normal_node       index  node_0 node_1 ...
condif_heat_edge_normal_element_node index  element local_node_0 local_node_1 ...
```

The same forms apply to the other families, with the family name in place of `condif_heat_edge_normal`:

- `_node index node_0 node_1 ...` lists global node numbers. List every node of each side that must be loaded:
  two nodes for a linear two-dimensional element, three for a quadratic one, the surface nodes in three
  dimensions.
- `_element_node index element local_node_0 local_node_1 ...` lists one element and the local node positions of
  a side of that element, counted from 0 (the first node of the element is 0).

All restriction records are INTEGER records of variable length; the master load record is DOUBLE PRECISION.
See `db_records_initialize()` in `db_records.cc`.

## Parameters

| Parameter | Meaning |
|---|---|
| `index` | Index of the edge load record. The restriction record must have the same index as the load record. |
| `node_0 ...` | Global node numbers. A side is loaded only when all its nodes are listed. |
| `element` | Element number of the side to select. |
| `local_node_0 ...` | Local node positions of the side inside that element, counted from 0. All nodes of a side must be listed. |

## Example

```tochnog
(
Unit quad4, E = 1, nu = 0. The right edge (nodes 2 and 4) is fixed in
x. The load force_element_edge acts on the left side only: the node
restriction lists nodes 1 and 3, the two nodes of that side.
)
echo -no
number_of_space_dimensions 2
materi_velocity
materi_displacement
materi_stress
end_initia
node 1 0 0
node 2 1 0
node 3 0 1
node 4 1 1
element 1 -quad4 1 2 3 4
group_type 0 -materi
group_materi_elasti_young 0 1
group_materi_elasti_poisson 0 0
group_materi_memory 0 -total_linear
bounda_dof 0 2 -velx
bounda_dof 1 4 -velx
bounda_dof 2 1 -vely
bounda_dof 3 2 -vely
bounda_time 0 0 0 1 0
force_element_edge 0 1 0
geometry_point 1 0 0 100
force_element_edge_geometry 0 -geometry_point 1
force_element_edge_node 0 1 3
control_timestep 0 1 1
target_item    1  -node_dof 1 -disx
target_value   1  1.0 1.e-8
target_item    2  -node_dof 3 -disx
target_value   2  1.0 1.e-8
end_data
```

Both targets pass: nodes 1 and 3 reach `disx` 1, a uniaxial bar. The bottom side (nodes 1 and 2) has only node
1 in the list and gets no load.

## Notes

- In one dimension the two ends of a `-bar2` are one-node sides. There a single node in the list selects that
  end. In two and three dimensions a single node selects no side and receives no load.
- The `..._node_factor` records of some families are per-node values of the load, not node restrictions.
- The `..._element`, `..._element_group` and `..._element_side` records of the same families select whole
  elements or element sides.

## Differences with the Professional version

No known differences.

## See also

- [condif_heat_edge_normal](condif_heat_edge_normal.md)
- [support_edge_normal](support_edge_normal.md)

## History

- The restrictions select element sides whose nodes are all listed, as the Professional; before, nodes were
  checked one by one and a corner node also loaded the adjacent sides (`K04`, 2026-10-06).
