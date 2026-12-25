# control_print_vtk_node_method

`control_print_vtk_node_method` chooses which node coordinates are written in the `POINTS` block of the `.vtk` files of `control_print_vtk` at the same control index.

**Status:** complete

## Description
The default `-node_start_refined` writes the `node_start_refined` coordinates of each node when that record exists and falls back to the stored `node` coordinates otherwise. `-node` writes the stored coordinates. `-node_deformed_mesh` adds the nodal displacement to the stored coordinates when `materi_displacement` is initialized; without that initialization it also writes the stored coordinates.

The record only changes the `POINTS` block. The `VECTORS coord` point field written by [control_print_vtk_coord](control_print_vtk_coord.md) always holds the stored `node` coordinates, also when `POINTS` holds refined or deformed coordinates.

## Syntax
```
control_print_vtk_node_method  index  node_type
```
`index` is the control index of a [control_print_vtk](control_print_vtk.md) record, which is a required parent record. `node_type` is one of `-node`, `-node_start_refined` or `-node_deformed_mesh`; any other value behaves like `-node` without an error.

When the control record is absent, the global [print_vtk_node_type](print_vtk_node_type.md) record applies (also accepted under its older name `print_vtk_node_method`); when that is also absent, the default is `-node_start_refined`.

## Parameters
| Parameter | Meaning |
|---|---|
| `index` | Control index of the parent `control_print_vtk` record. |
| `-node_start_refined` | Use `node_start_refined` coordinates when the record exists for the node, otherwise the stored coordinates (default). |
| `-node` | Use the stored `node` coordinates. |
| `-node_deformed_mesh` | Use stored coordinates plus the nodal displacement when `materi_displacement` is active; otherwise the stored coordinates. |
| any other value | Fall back to the stored coordinates without validation or error. |

## Example
The same compressed column printed twice with the separate-index mode: index 40 writes the stored coordinates and index 41 adds the displacement:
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
group_type 0 -materi
group_materi_memory 0 -total
group_materi_elasti_young 0 1000
group_materi_elasti_poisson 0 0
geometry_line 1 0 0 1 0 0.01
geometry_line 2 0 0 0 1 0.01
geometry_line 3 0 1 1 1 0.01
bounda_dof 0 -geometry_line 1 -vely
bounda_dof 1 -geometry_line 2 -velx
bounda_dof 2 -geometry_line 3 -vely
bounda_time 2 0 -0.01 100 -0.01
control_timestep 40 0.05 0.1
control_timestep 41 0.05 0.1
control_print_vtk 40 -separate_index
control_print_vtk 41 -separate_index
control_print_vtk_node_method 40 -node
control_print_vtk_node_method 41 -node_deformed_mesh
end_data
```
`<base>_040.vtk` has the stored `POINTS`; `<base>_041.vtk` has the deformed ones, while the `VECTORS coord` field of both files keeps the stored coordinates.

## Output
The selected coordinates are written in `POINTS` as three values per node, with `0.0` beyond `ndim`. The `coord` field, when written, is always the stored coordinates. With `-node_deformed_mesh`, the displacement of each node is added to its stored coordinate; the displacement comes from `materi_displacement`.

## Notes
The record metadata is defined in `db_records.cc` `db_records_initialize()`: type `INTEGER`, length 1, class `CONTROL`, required parent `CONTROL_PRINT_VTK`. The reader is `print_vt.cc` `print_vtk()`, which obtains the value through `print_option()` in `miscel.cc` with the global `PRINT_VTK_NODE_TYPE` record and the default `-NODE_START_REFINED`. The aliases `control_print_vtk_node_type` and `print_vtk_node_method` are mapped in `database.cc`.

The `POINTS` loop tests `-node_deformed_mesh` first, then `-node_start_refined` for a node that has an active `NODE_START_REFINED` record, and otherwise writes the stored `node` coordinates. That final branch also receives `-node` and any unrecognised value, which is why the record has no validation error. The `coord` field is written from `NODE` separately, independent of this selection.

## Differences with the Professional version
None known.

## See also
[control_print_vtk](control_print_vtk.md), [print_vtk_node_type](print_vtk_node_type.md), [control_print_vtk_coord](control_print_vtk_coord.md)
