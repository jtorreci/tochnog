# geometry_list

Defines a geometry entity as a list of node numbers.

**Status:** complete

## Description

`geometry_list` makes a list of node numbers behave as a geometry entity. A node is in the geometry if and only if its number appears in the list; coordinates, distances and projections play no part. It is the exact way to select a known set of nodes, for example nodes exported from a pre-processor or the nodes of a hand-made boundary, wherever a geometry is accepted.

The list can be used as the geometry of `bounda_dof`, `bounda_force`, `force_element_volume_geometry`, the deletion, refinement and merge records, `data_put` and `data_delete`, `control_print_node_geometry`, the geometry present prints and as a member of a geometry set.

Node membership only:
- an element selection such as a deletion region uses the node membership like any other geometry: an element is selected according to its nodes, and the list holds node numbers only;
- a test of a coordinate without a node number, for example a post point or the average coordinate of an element, is never in a `geometry_list`;
- the projection of a list node is the node itself, so a geometry adjustment leaves list nodes where they are;
- `change_geometry` cannot be applied to a `geometry_list`: the run stops with `Sorry: CHANGE_GEOMETRY not available for GEOMETRY_LIST.`

## Syntax

```
geometry_list index node_0 [node_1 ...]
bounda_dof 0 -geometry_list index -velx
```

## Parameters

| Parameter | Meaning |
|---|---|
| `index` | Integer geometry index, like the index of any other geometry entity. |
| `node_n` | Integer number of a node. |

- The record is a variable-length integer list after the index (`db_records.cc`); at most `DATA_ITEM_SIZE` (190) node numbers fit in one record.
- A list without any node number is an input error, and using an index that has no `geometry_list` record stops the run with a data error for `geometry_list`.
- The same node number may appear more than once without effect.
- A node in a list is reported by `node_geometry_present` as `-geometry_list <index>`, in record-name order (before `-geometry_point`).

## Example

```tochnog
echo -no
number_of_space_dimensions 2
materi_velocity
materi_displacement
materi_stress
condif_temperature
end_initia
node 1 0. 0.
node 2 1. 0.
node 3 2. 0.
node 4 0. 1.
node 5 1. 1.
node 6 2. 1.
element 1 -quad4 1 2 5 4
element 2 -quad4 2 3 6 5
group_type 0 -materi -condif
group_materi_elasti_young 0 1000.
group_materi_elasti_poisson 0 0.
group_condif_density 0 1.
group_condif_capacity 0 1.
group_condif_conductivity 0 1.
geometry_list 1 1 4
geometry_list 2 3 6
bounda_dof 0 -geometry_list 1 -temp
bounda_time 0 0. 0. 100. 0.
bounda_dof 1 -geometry_list 2 -temp
bounda_time 1 0. 10. 100. 10.
control_timestep 0 1. 1.
end_data
```

List 1 holds the two nodes of the left edge and list 2 the two nodes of the right edge. The temperature is 0 at nodes 1 and 4 and 10 at nodes 3 and 6; the temperature of the inner nodes 2 and 5 is interpolated.

## Output

The list writes no record of its own. A `node_geometry_present` record, filled with `print_node_geometry_present -yes`, reports `-geometry_list <index>` for the nodes of the list.

## Notes

- `geometry()` in `geometry.cc` has a branch for `-GEOMETRY_LIST`: with a node number it scans the list for that node, and without a node number it is never in the geometry.
- Because the record is of the geometry class, every record that accepts a geometry name and index accepts `-geometry_list` without special handling.
- `node_geometry_present_calculate()` in `geometry.cc` scans `geometry_list` in record-name order; `change_geometry()` in `change.cc` refuses a list target.
- An element is in a `geometry_list` selection through its nodes only; there is no element-number form of the list.

## Differences with the Professional version

None known.

## See also

- [node_geometry_present](node_geometry_present.md)
- [bounda_dof](bounda_dof.md)
- [control_print_node_geometry](control_print_node_geometry.md)
- [geometry_options_2026](geometry_options_2026.md)

## History

Added on 2026-09-26 against the Professional manual sections 6.531 and 9.5; the element-selection and presence behaviour was verified against the Professional binary afterwards.
