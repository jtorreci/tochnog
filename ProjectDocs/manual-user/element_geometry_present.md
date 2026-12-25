# element_geometry_present

Lists, for every element, the geometries in which the element is present.

**Status:** complete

## Description

`element_geometry_present` is a diagnostic record: for every element it lists the geometries that contain that element. It shows at a glance whether a geometry record selects exactly the elements you expect, before you use it for a load, a boundary condition, a deletion or a refinement.

An element counts as present in a geometry when all its nodes are inside the geometry. The record `geometry_method`, indexed by the geometry number, changes that rule to "at least one node" or "the middle coordinate" (see [element_geometry_selection](element_geometry_selection.md)).

The list is filled at the start of every time step when `print_element_geometry_present` is `-yes` (default `-no`). Every step overwrites the list of the previous step. The switch `print_element_geometry_present_node_type` chooses which node coordinates the test uses. The record `node_geometry_present` is the same diagnostic for the nodes, see [node_geometry_present](node_geometry_present.md).

## Syntax

```
element_geometry_present <element> <geometry_name> <geometry_index> [<geometry_name> <geometry_index> ...]
print_element_geometry_present <switch>
print_element_geometry_present_node_type <node_type>
```

`element_geometry_present` is written by the program as a list of pairs: the name of the geometry entity, with its minus sign, followed by the index of that geometry record. An element present in two geometries has two pairs on its line. The two switches are global (no index).

## Parameters

| Parameter | Meaning |
|---|---|
| `element` | Element number; the index of the record. |
| `geometry_name` | Name of the geometry entity, for example `-geometry_quadrilateral`, `-geometry_line` or `-geometry_circle`. |
| `geometry_index` | Index of that geometry record in the input file. |
| `print_element_geometry_present` | `-yes`: fill `element_geometry_present` at the start of every step. `-no` (default): do not fill it. |
| `print_element_geometry_present_node_type` | Node coordinates of the membership test: `-node_start_refined` (default, the coordinates at the start of the calculation), `-node` (the current coordinates) or `-plus_displacement` (the node plus its nodal displacement). |

## Example

One `-quad4` element with two geometries: `geometry_quadrilateral 7` around the whole element, and `geometry_line 8` through the two bottom nodes. The element is present in the quadrilateral, and not in the line, because a line holds only two of its four nodes.

```tochnog
echo -no
number_of_space_dimensions 2
materi_velocity
materi_displacement
materi_stress
end_initia
node 1 0 0
node 2 1 0
node 3 1 1
node 4 0 1
element 1 -quad4 1 2 3 4
group_type 0 -materi
group_materi_memory 0 -total_linear
group_materi_elasti_young 0 1000.
group_materi_elasti_poisson 0 0.3
bounda_dof 0 1 4 -velx
bounda_dof 1 1 2 -vely
geometry_quadrilateral 7 -0.01 -0.01 1.01 -0.01 -0.01 1.01 1.01 1.01 0.001
geometry_line 8 0 0 1 0 0.01
control_timestep 0 0.1 0.1
print_element_geometry_present -yes
end_data
```

Look at the `.dbs` file: one `element_geometry_present` line, with the quadrilateral only.

```
element_geometry_present  1  -geometry_quadrilateral 7
```

## Output

- One line per element that is present in at least one geometry, in the `.dbs` database. An element that is present in none gets no line (`element_geometry_present_calculate()` deletes its entry).
- The list is made at the start of the step, before the mesh changes of that step (deletion, refinement). An element that is deleted later in the step loses its line with the other records of the element. A refinement in the step leaves the lists of the step start on the element numbers they had.
- The switches `print_element_geometry_present` and `print_element_geometry_present_node_type` also appear in the `.dbs` database like every other input record.

## Notes

- `element_geometry_present_calculate()` in `geometry.cc` fills the record; it is called from `step_start()` in `top.cc` at the start of every time step, in the same place as `node_geometry_present_calculate()`. With `print_element_geometry_present` at `-no` the routine returns at once and no record is made.
- The membership test is `element_in_geometry()` in `geometry.cc` with the method of `geometry_method_get()`: with the default `-all` every node of the element must be inside; with `-any` one node is enough; with `-average` the middle coordinate, the mean of the node coordinates, is inside. With `-average` the geometry is tested as a point, so the node-based geometry options and `geometry_node_type` do not apply.
- The node coordinates come from `print_element_geometry_present_node_type`, negated and used as the record that holds them. A per-geometry `geometry_node_type` overrides the switch for its own geometry ([geometry_node_type](geometry_node_type.md)). `-plus_displacement` adds the nodal displacement, so it only differs from `-node` when `materi_displacement` is active.
- The membership test is made with `-project_exact`; a `geometry_projection_type` of the geometry itself overrides that for its geometry.
- The scan covers the geometry entities of the model: `geometry_brick`, `geometry_circle`, `geometry_circle_part`, `geometry_circle_segment`, `geometry_circle_smallsegment`, `geometry_cylinder`, `geometry_cylinder_part`, `geometry_cylinder_segment`, `geometry_ellipse`, `geometry_hexahedral`, `geometry_line`, `geometry_list`, `geometry_point`, `geometry_polynomial`, `geometry_quadrilateral`, `geometry_sphere`, `geometry_sphere_segment`, `geometry_tetrahedral` and `geometry_triangle`. A `geometry_set` is not listed as an entity; its member geometries are listed.
- `ELEMENT_GEOMETRY_PRESENT` in `db_records.cc` is an integer record of the `ELEMENT` class with variable length up to `DATA_ITEM_SIZE` values; `PRINT_ELEMENT_GEOMETRY_PRESENT` and `PRINT_ELEMENT_GEOMETRY_PRESENT_NODE_TYPE` are integer records of one value without index.

## Differences with the Professional version

- `-plus_displacement` in `print_element_geometry_present_node_type` is accepted here and used as the manual says; the Professional rejects the word with `I do not know : -plus_displacement`, although its manual lists it (row `EGP-PLUS-DISP`).
- The default `-node_start_refined`, `-node` and the rule that an element is present when all its nodes are in the geometry agree with the Professional.

## See also

- [element_geometry_selection](element_geometry_selection.md)
- [node_geometry_present](node_geometry_present.md)
- [geometry_node_type](geometry_node_type.md)

## History

- The word `-plus_displacement` was registered for this switch, for `geometry_node_type` and for `print_node_geometry_present_node_type` in F5 T2 V3 (2026-11-02); before that the GNU rejected it as the Professional still does.
