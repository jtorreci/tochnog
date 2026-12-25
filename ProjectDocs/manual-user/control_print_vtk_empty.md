# control_print_vtk_empty

`control_print_vtk_empty` selects whether elements marked empty by the solver are included in the `.vtk` files of `control_print_vtk` at the same control index.

**Status:** complete

## Description
The solver marks an element as empty when none of its nodes carries a positive diffusion or density value; such elements are skipped by the element loop and have no results. With the default value the empty elements are still written as cells. With `-no` they are left out of the cell count, the `CELLS` and `CELL_TYPES` blocks and the cell-data block, while the node list and the file itself remain in place.

An element counts as empty only when its `element_empty` record is `-yes`. An element with value `-front` is included in every case. The record does not validate its value: any value other than `-no` behaves like the default `-yes`.

## Syntax
```
control_print_vtk_empty  index  switch
```
`index` is the control index of a [control_print_vtk](control_print_vtk.md) record, which is a required parent record. `switch` is `-yes` (default) to include empty elements, `-no` to exclude them, or any other value to include them.

## Parameters
| Parameter | Meaning |
|---|---|
| `index` | Control index of the parent `control_print_vtk` record. |
| `-yes` | Include elements whose `element_empty` record is `-yes` (default). |
| `-no` | Exclude those elements from the cell count and from the cell data. |
| any other value | Behave like `-yes`; the value is not validated. |

## Example
Two elements where the second has zero density on all its nodes and is marked empty; index 35 keeps both cells and index 36 drops the empty one:
```tochnog
echo -no
number_of_space_dimensions 2
materi_density
materi_velocity
materi_velocity_integrated
materi_stress
end_initia
node 1 0 0
node 2 1 0
node 3 0 1
node 4 1 1
node 5 2 0
node 6 3 0
node 7 2 1
node 8 3 1
element 1 -quad4 1 2 3 4
element 2 -quad4 5 6 7 8
element_group 1 0
element_group 2 0
group_type 0 -materi
group_materi_memory 0 -updated_without_rotation
group_materi_elasti_young 0 1000
group_materi_elasti_poisson 0 0
group_materi_density 0 1
options_convection -no
options_inertia -no
options_mesh -fixed_in_space -fixed_in_space
options_processors 1
options_stabilization -static
bounda_unknown 0 -ra 1 2 5 6 -ra -vely
bounda_unknown 1 -ra 1 2 5 6 -ra -velx
bounda_unknown 2 -ra 3 4 7 8 -ra -vely
bounda_time 0 0 0 100 0
bounda_time 1 0 0 100 0
bounda_time 2 0 -0.01 100 -0.01
control_timestep 35 0.05 0.1
control_timestep 36 0.05 0.1
control_print_vtk 35 -separate_index
control_print_vtk 36 -separate_index
control_print_vtk_empty 36 -no
node_dof 1 1 0 0 0 0 0 0 0 0 0 0
node_dof 2 1 0 0 0 0 0 0 0 0 0 0
node_dof 3 1 0 0 0 0 0 0 0 0 0 0
node_dof 4 1 0 0 0 0 0 0 0 0 0 0
node_dof 5 0 0 0 0 0 0 0 0 0 0 0
node_dof 6 0 0 0 0 0 0 0 0 0 0 0
node_dof 7 0 0 0 0 0 0 0 0 0 0 0
node_dof 8 0 0 0 0 0 0 0 0 0 0 0
end_data
```
`<base>_035.vtk` contains both cells; `<base>_036.vtk` contains only the non-empty element.

## Output
The file names are selected by `control_print_vtk`. With `-no` the skipped elements do not contribute to the `CELLS` count and total, are absent from the `CELLS` and `CELL_TYPES` lists, and are absent from the `element_group` cell data. The `POINTS` count and coordinates are unchanged, so node indices in the remaining cells stay valid. The file is still created even when every element is skipped; it then contains zero cells.

## Notes
The record metadata is defined in `db_records.cc` `db_records_initialize()`: type `INTEGER`, length 1, class `CONTROL`, required parent `CONTROL_PRINT_VTK`. The reader is `print_vt.cc` `print_vtk()`, which reads the value with `db_get_if_exists()` against the default `-yes` and calls the file-local helper `vtk_element_is_empty()`, which returns true only for an `element_empty` value of `-yes`.

`element_empty` is computed by the solver in `elem.cc`: for `materi_diffusion` an element is empty when no node reaches the diffusion minimum (default `EPS_MATERI_DIFFUSION_MINIMUM`, 0.5), and for `materi_density` when no node reaches the density minimum (default `EPS_MATERI_DENSITY_MINIMUM`, 1e-9); the records `materi_diffusion_minimum` and `materi_density_minimum` can override the thresholds. The value is `-yes` when no node qualifies, `-front` when some qualify and `-no` when all qualify; only `-yes` is treated as empty by the VTK writer.

Because the empty-element skip runs before the element-type check in the `CELLS` counting loop, a skipped empty element does not cause the illegal-element error.

## Differences with the Professional version
None known.

## See also
[control_print_vtk](control_print_vtk.md), [control_print_vtk_dof](control_print_vtk_dof.md), [print_vtk_group](print_vtk_group.md)
