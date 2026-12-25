# node_geometry_present

Per node, the list of geometries in which the node is present, filled when the print switch is on.

**Status:** complete

## Description

`node_geometry_present` is a per-node output record. For every node it holds the list of geometries that contain the node at the start of a time step. It is a diagnostic record: it shows whether the geometries of the input, which select boundary nodes, refine, delete or load a region, include exactly the nodes intended.

The record is filled by `node_geometry_present_calculate()` in `geometry.cc`, which is called from `step_start()` in `top.cc`, only when `print_node_geometry_present` is `-yes`. Every step overwrites the list of the previous step, so the database holds the list of the last step, and a node that lies in no geometry has no record.

The print switch and its companion record `print_node_geometry_present_node_type` have no index; both are global switches of the run. The coordinate type decides which position of a node is compared with the geometry: the default `-node_start_refined` uses the reference coordinates of the `node_start_refined` record, which the mesh motion of the steps does not change, so the geometry of a moving mesh is tested against the start positions. `-node` uses the current coordinates at the start of the step, and `-plus_displacement` adds the nodal displacement to them. A `geometry_node_type` record of an individual geometry overrides the choice for its own geometry ([geometry_node_type](geometry_node_type.md)).

The record itself is accepted by the input reader but a value there has no use: the program overwrites it on every step while the switch is on and leaves it unchanged while the switch is off.

## Syntax

```
print_node_geometry_present            -yes|-no
print_node_geometry_present_node_type  -node_start_refined|-node|-plus_displacement
node_geometry_present                  node  geometry_name_0 geometry_index_0 [geometry_name_1 geometry_index_1 ...]
```

## Parameters

| Parameter | Meaning |
|---|---|
| `print_node_geometry_present` | One integer switch, no index. `-yes` fills `node_geometry_present` at every step, `-no` or no record leaves it alone. Default `-no`. |
| `print_node_geometry_present_node_type` | One integer keyword value, no index. `-node_start_refined`: the start coordinates of the node, the default when the record is absent. `-node`: the current node coordinates. `-plus_displacement`: the current node coordinates plus the nodal displacement, the same as the current coordinates in a model without displacement dofs. |
| `node_geometry_present` (record) | Integer pairs after the node number: the name of a geometry and its index. Position 0 is the name of the first geometry and position 1 its index, position 2 and 3 the second geometry, and so on. |

The geometries scanned are the geometry entities of the run, in the order of the entity list in `geometry.cc` (brick, circle, circle_part, circle_segment, circle_smallsegment, cylinder, cylinder_part, cylinder_segment, ellipse, hexahedral, line, `geometry_list`, point, polynomial, quadrilateral, sphere, sphere_segment, tetrahedral, triangle), and within one entity type by geometry index. A node in a `geometry_list` is therefore reported as `-geometry_list <index>`, before any `-geometry_point`, `-geometry_quadrilateral` or `-geometry_triangle` that also contains it.

The record of a node with many geometries grows in pairs; the maximum number of values of one record is `DATA_ITEM_SIZE`. A node in more pairs than that stops the run with `Error detected for data item : node_geometry_present`, while the switch is on.

## Example

A single `-quad4` element with `geometry_list 1` holding nodes 1 and 2. The print switch is on with the default coordinate type.

```tochnog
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
geometry_list 1 1 2
print_node_geometry_present -yes
group_type 0 -materi
group_materi_elasti_young 0 1000.
group_materi_elasti_poisson 0 0.
group_materi_memory 0 -total_linear
bounda_dof 0 -ra 1 2 -ra -vely
bounda_time 0 0. 0. 1. -0.01
control_timestep 0 1. 1.
end_data
```

In the database, nodes 1 and 2 carry `node_geometry_present <node> -geometry_list 1`; nodes 3 and 4 carry no record, because they lie in no geometry.

## Output

`node_geometry_present <node> <geometry name> <geometry index> ...` in the database, written by `control_print_database -yes`. The name is written as the geometry keyword of the entity, so the pairs are readable as they are.

A `target_item` reads one value of the record by its node index and its value number, which starts at 0: `target_item 0 -node_geometry_present <node> 0` compares the name value of the first geometry of that node, and value number 1 compares its index. A `target_item` with a value number beyond the record length stops with a data error for `target_item`.

## Notes

- The fill routine is `node_geometry_present_calculate()` in `geometry.cc`; the records are registered in `db_records.cc` as `print_node_geometry_present` and `print_node_geometry_present_node_type` (one integer, no index) and `node_geometry_present` (integer, variable length, node class).
- The per-element counterpart is [element_geometry_present](element_geometry_present.md): the geometries in which every node of an element is present.
- The record is deleted for a node that lies in no geometry, so a step without any present geometry leaves no record of that node.
- The geometry check itself is `geometry()` in `geometry.cc`; it also applies the `geometry_node_type` override of each geometry.

## Differences with the Professional version

- The word `-plus_displacement` of `print_node_geometry_present_node_type` is accepted by the GNU version; the Professional version rejects it in this record and in `geometry_node_type`: [EGP-PLUS-DISP](../DIVERGENCES-PROFESSIONAL.md#egp-plus-disp).

## See also

- [element_geometry_present](element_geometry_present.md)
- [geometry_node_type](geometry_node_type.md)
- [geometry_list](geometry_list.md)

## History

The print switch, the coordinate-type record and the presence fill were added for the Professional manual records 6.886, 6.995 and 6.996, calibrated against the Professional binary; the per-geometry `geometry_node_type` override was part of the same work.
