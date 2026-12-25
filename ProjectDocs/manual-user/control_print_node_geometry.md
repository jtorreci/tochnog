# control_print_node_geometry

`control_print_node_geometry` restricts `control_print_node` with the same index to the nodes that lie on one geometry record.

**Status:** complete

## Description
The record defines a geometry filter for [control_print_node](control_print_node.md) at the same control index. Only nodes inside the given geometry entity are written to the files; all other nodes are omitted. Each active node is passed to `geometry()` and projected onto the geometry entity with `PROJECT_EXACT`; the geometry record determines acceptance.

The projection uses the coordinates of `node_start_refined` when any `node_start_refined` record exists, and the stored `node` coordinates otherwise. The exact projection mode `PROJECT_EXACT` is used.

## Syntax
```
control_print_node_geometry <index> <geometry_item> <geometry_index>
```
The record has exactly two values after the index: the negative keyword of a geometry record and its integer index.

## Parameters
| Parameter | Meaning |
|---|---|
| `index` | Integer control index of the parent `control_print_node`. |
| `geometry_item` | Negative keyword of a geometry record, such as `-geometry_line`, whose data class is `GEOMETRY`. A nonnegative value or a record of another class is an input error. |
| `geometry_index` | Integer index of that geometry record. |

## Example
A unit square with a geometry line on its bottom edge from `(0, 0)` to `(1, 0)`. Only nodes 1 and 2 lie on the line, so `vely.0054` has two lines.
```tochnog
echo -no
number_of_space_dimensions 2
materi_velocity
materi_displacement
materi_stress
end_initia

bounda_time  0  0 0 100 0
bounda_time  1  0 0 100 0
bounda_time  2  0 -0.01 100 -0.01
bounda_unknown  0  -ra 1 4 -ra -velx
bounda_unknown  1  -ra 1 2 -ra -vely
bounda_unknown  2  -ra 3 4 -ra -vely
control_print_node  54  -node_dof -vely
control_print_node_geometry  54  -geometry_line 0
control_timestep  54  1 1
element  1  -quad4 1 2 3 4
element_group  1  0
geometry_line  0  0 0 1 0 1e-05
group_materi_density  0  1
group_materi_elasti_poisson  0  0
group_materi_elasti_young  0  1000
group_materi_memory  0  -total
group_type  0  -materi
node  1  0 0
node  2  1 0
node  3  0 1
node  4  1 1
options_convection   -no
options_inertia   -no
options_mesh   -fixed_in_space -fixed_in_space
options_processors   1
options_stabilization   -static
end_data
```

## Output
The files of [control_print_node](control_print_node.md) contain only the accepted nodes. The filter runs before the optional sort, so sorting applies to the accepted nodes only.

## Notes
Record metadata is defined in `db_records.cc` `db_records_initialize()`: `control_print_node_geometry` is a two-value `INTEGER` record of class `CONTROL` whose required parent is `control_print_node` at the same index.

`print_node.cc` `print_node()` reads the two values, checks that the first is a negative `GEOMETRY` class record, and decides once per call whether the node coordinates come from `node_start_refined` or `node`. For each active node it calls `geometry.cc` `geometry()` with `PROJECT_EXACT`.

## Differences with the Professional version
None known.

## See also
[control_print_node](control_print_node.md), [control_print_node_sort](control_print_node_sort.md)
