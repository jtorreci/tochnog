# control_print_node_sort

`control_print_node_sort` writes the lines of `control_print_node` at the same index in ascending order of a sort key.

**Status:** complete

## Description
The record sorts the output of [control_print_node](control_print_node.md) at the same control index. One integer token selects the key:

- `-angle` sorts by the angle written by [control_print_node_angular](control_print_node_angular.md); it is accepted only when that record is active at the same index, and then it is the only accepted token.
- `-x` sorts by the x coordinate in any dimension; it is accepted only when the angular record is not active.
- `-y` sorts by the y coordinate in 2D and 3D; it is an error in 1D.
- `-z` sorts by the z coordinate in 3D only; it is an error in 1D and 2D.

Any other token, `-angle` without an active angular record, `-x`, `-y` or `-z` with an active angular record, and `-y` or `-z` in a dimension that lacks the coordinate are input errors. When the record is absent, the nodes are written in node-number order.

The sort uses the `node` coordinates of each active node and is ascending and stable: nodes with equal keys keep their node-number order. The implementation is an insertion sort over a precomputed key array.

## Syntax
```
control_print_node_sort <index> <-angle|-x|-y|-z>
```
One sort token.

## Parameters
| Parameter | Meaning |
|---|---|
| `index` | Integer control index of the parent `control_print_node`. |
| `sort_method` | `-angle` when the angular record is active at the same index; otherwise `-x` in any dimension, `-y` in 2D or 3D, `-z` in 3D. |

## Example
A unit square whose node numbers are not ordered by `y`: node 1 is at `(0, 1)`, node 2 at `(0, 0)`, node 3 at `(1, 1)` and node 4 at `(1, 0)`. Without sort the file starts with node 1; with `-y` the two nodes at `y = 0` come first and the two nodes at `y = 1` come last.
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
bounda_unknown  1  -ra 2 4 -ra -vely
bounda_unknown  2  -ra 1 3 -ra -vely
control_print_node  57  -node_dof -vely
control_print_node_sort  57  -y
control_timestep  57  1 1
element  1  -quad4 2 4 1 3
element_group  1  0
group_materi_density  0  1
group_materi_elasti_poisson  0  0
group_materi_elasti_young  0  1000
group_materi_memory  0  -total
group_type  0  -materi
node  1  0 1
node  2  0 0
node  3  1 1
node  4  1 0
options_convection   -no
options_inertia   -no
options_mesh   -fixed_in_space -fixed_in_space
options_processors   1
options_stabilization   -static
end_data
```

## Output
The files of [control_print_node](control_print_node.md) contain the same lines in sorted order. The sort does not change the values or the number of lines.

## Notes
Record metadata is defined in `db_records.cc` `db_records_initialize()`: `control_print_node_sort` is a single-value `INTEGER` record of class `CONTROL` whose required parent is `control_print_node` at the same index.

`print_node.cc` `print_node()` reads the token, validates it against the dimension and the presence of an angular record, computes the sort key of every accepted node, and reorders the node list before writing the files.

## Differences with the Professional version
None known.

## See also
[control_print_node](control_print_node.md), [control_print_node_angular](control_print_node_angular.md), [control_print_node_geometry](control_print_node_geometry.md)
