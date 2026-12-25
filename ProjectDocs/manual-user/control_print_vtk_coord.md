# control_print_vtk_coord

`control_print_vtk_coord` selects whether the stored node coordinates are written as the `VECTORS coord` point field in the `.vtk` files of `control_print_vtk` at the same control index.

**Status:** complete

## Description
With the default value the file contains a `VECTORS coord` block at the start of `POINT_DATA`, holding the stored `node` coordinates of every node. With `-no` that block is omitted. The `POINTS` mesh block is always written, whatever the value, so that a post-processor can open the file.

The `coord` vector always holds the stored coordinates. It is independent of [control_print_vtk_node_method](control_print_vtk_node_method.md): when the `POINTS` block holds start-refined or deformed coordinates, `coord` still carries the stored ones.

## Syntax
```
control_print_vtk_coord  index  switch
```
`index` is the control index of a [control_print_vtk](control_print_vtk.md) record, which is a required parent record. `switch` is `-yes` (or any value other than `-no`) to write the vector, or `-no` to omit it. When the control record is absent, the global [print_vtk_coord](print_vtk_coord.md) record applies; when that is also absent, the default is `-yes`.

## Parameters
| Parameter | Meaning |
|---|---|
| `index` | Control index of the parent `control_print_vtk` record. |
| `-yes` | Write `VECTORS coord` with the stored node coordinates (default). |
| `-no` | Omit `VECTORS coord`; `POINTS` is still written. |
| any other value | Behave like `-yes`; the value is not validated. |

## Example
Two control indices: index 30 uses the default and index 31 turns the coordinate vector off:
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
group_materi_memory 0 -total_linear
group_materi_elasti_young 0 1000.
group_materi_elasti_poisson 0 0.3
geometry_line 1 0 0 1 0 0.01
geometry_line 2 0 0 0 1 0.01
geometry_line 3 0 1 1 1 0.01
bounda_dof 0 -geometry_line 1 -vely
bounda_dof 1 -geometry_line 2 -velx
bounda_dof 2 -geometry_line 3 -vely
bounda_time 2 0 0 1 0.02
control_timestep 30 0.1 0.2
control_timestep 31 0.1 0.2
control_print_vtk 30 -separate_index
control_print_vtk 31 -separate_index
control_print_vtk_coord 31 -no
end_data
```
`<base>_030.vtk` contains `VECTORS coord` with the stored coordinates; `<base>_031.vtk` omits that field but keeps the `POINTS` block.

## Output
When the field is written, `POINT_DATA` begins with `VECTORS coord double` followed by one line of three coordinates per node; components beyond `ndim` are `0.0`. The values come from the stored `node` coordinates of the print version. With `-no` and no primary unknown declared, no `POINT_DATA` section is written at all; with primary unknowns, `POINT_DATA` remains for their fields and only the `coord` vector is absent.

## Notes
The record metadata is defined in `db_records.cc` `db_records_initialize()`: type `INTEGER`, length 1, class `CONTROL`, required parent `CONTROL_PRINT_VTK`. The reader is `print_vt.cc` `print_vtk()`, which obtains the value through `print_option()` in `miscel.cc` with the global `PRINT_VTK_COORD` record and the default `-yes`. The `POINTS` block is written unconditionally in `print_vtk()`.

## Differences with the Professional version
None known.

## See also
[control_print_vtk](control_print_vtk.md), [print_vtk_coord](print_vtk_coord.md), [control_print_vtk_node_method](control_print_vtk_node_method.md)
