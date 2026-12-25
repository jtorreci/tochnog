# control_print_node

`control_print_node` writes one or more selected parts of a nodal data record to ASCII text files, one file per selected part.

**Status:** complete

## Description
The record prints a nodal data record whose name starts with `node`, for example `node_dof`, `node_dof_calcul` or `node_rhside`. One file is produced for every selected part, and every file is rewritten at each allowed print of the control index, so it holds the lines of the last print.

The first value is the record to print. The remaining values select the parts. A negative value is a dof label for `node_dof` or a post_calcul selection for `node_dof_calcul`; for any other node record a negative value is an input error. A nonnegative value is a zero-based part position. When no part is given, every part of the record is selected: the `nuknwn` unknowns for `node_dof`, the number of post_calcul items for `node_dof_calcul`, and the record length for other node records.

For `node_dof_calcul`, a negative selection is matched against the post_calcul item names. An exact item name selects that item alone. Otherwise the selection matches every item whose underlying unknown equals the token or whose item name contains the token as a substring, so one token can produce several files. A selection that matches no item is an input error, and `node_dof_calcul` without an active `post_calcul` record is also an input error.

The companion records modify this output: [control_print_node_angular](control_print_node_angular.md) replaces the coordinates by an angle, [control_print_node_angular_middle](control_print_node_angular_middle.md) sets the angle middle point, [control_print_node_geometry](control_print_node_geometry.md) filters the nodes, [control_print_node_sort](control_print_node_sort.md) sorts the lines and [control_print_node_zero](control_print_node_zero.md) suppresses zero values.

## Syntax
```
control_print_node <index> <node_record> [part ...]
```
`<index>` is the control index of the print and the suffix of every output file. `<node_record>` is a negative token whose registered name starts with `node`.

## Parameters
| Parameter | Meaning |
|---|---|
| `index` | Integer control index of the print. |
| `node_record` | Required negative token of a record whose name starts with `node` and whose type is `INTEGER` or `DOUBLE_PRECISION`. |
| `part` | Optional parts to print. Negative tokens are dof labels for `node_dof` or post_calcul selections for `node_dof_calcul`; negative tokens on other records are an error. Nonnegative values are zero-based part positions. Omitted means every part. |

## Example
A unit square with `velx` prescribed to `0` at the bottom and `vely` to `-0.01` at the top. The run writes `velx.0010` and `vely.0010`, each with four lines.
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
control_print_node  10  -node_dof -velx -vely
control_timestep  10  1 1
element  1  -quad4 1 2 3 4
element_group  1  0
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
Every selected part writes a file named `<base>.<index>`, where `<index>` is formatted with four digits (`%04ld`, for example `velx.0010`). `<base>` is the dof label or post_calcul item name for a named part, and `<record>_<part>` for a numeric part or when the parts are omitted.

A line contains the `ndim` nodal coordinates followed by the value: each real number is written as `%.12e`, and an integer record is written as an integer. With [control_print_node_angular](control_print_node_angular.md) the coordinates are replaced by one angle in degrees. Nodes that are not active for the printed record, and parts beyond the record length of a node, are not written; the file is still created and can be empty.

## Notes
Record metadata is defined in `db_records.cc` `db_records_initialize()`: `control_print_node` is a variable-length `INTEGER` record of class `CONTROL` with no required parent.

`top.cc` `step_close()` calls `print_node.cc` `print_node( icontrol, ival, nval )` when the record is active at the control index. The routine validates the record name prefix and type, expands the parts into file names and value positions, collects the active nodes (applying the geometry filter), applies the optional sort, and writes each file with truncation.

## Differences with the Professional version
The file name of numeric parts is a GNU choice (`<record>_<part>.<index>` with a four-digit index); the manual only shows the label form. See [PRINT-DECISIONS](../DIVERGENCES-PROFESSIONAL.md).

## See also
[control_print_node_angular](control_print_node_angular.md), [control_print_node_angular_middle](control_print_node_angular_middle.md), [control_print_node_geometry](control_print_node_geometry.md), [control_print_node_sort](control_print_node_sort.md), [control_print_node_zero](control_print_node_zero.md)

## History
The four-digit index and the rewrite-per-print naming follow C174 (2026-12-09). Exact post_calcul item-name selection is C139 (2026-12-08).
