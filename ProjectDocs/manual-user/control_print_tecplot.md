# control_print_tecplot

`control_print_tecplot` writes the nodal results in Tecplot ASCII format at the time steps of the control index.

**Status:** complete

## Description
The record selects how the Tecplot output is named and whether it is produced at all. It can append every print of a run to one file, write one file per control index, write one file per print, force a mesh block, or select an eigen mode index. The mesh and nodal values come from the current state of the calculation.

## Syntax
```
control_print_tecplot  index  switch
```
`index` is the control index of a [control_timestep](control_timestep.md) record; the print runs at the time steps of that index. The second field is one value:

| Value | Meaning |
|---|---|
| `-no` | Write nothing. |
| `-yes` | Append to `<base>.plt`; the first such print of a run truncates and rewrites the file. |
| `-separate_index` | Write `<base>_<index>.plt` with the control index in four digits; each print truncates that file, so it holds the last state of the index. |
| `-separate_sequential` | Write `<base>_<counter>.plt` with a counter in four digits starting at 0, one new file per print. |
| `-mesh` | Append to `<base>.plt` as `-yes` and write the mesh block in this print too. |
| nonnegative integer | Select the eigen mode with this 0-based index for the coordinate block, and write to `<base>.plt`. The value must be smaller than the number of values in `control_eigen_values`; a larger value stops the run with an input error for `control_print_tecplot`. |
| any other value | Treated like `-yes`: append to `<base>.plt`. |

`<base>` is the input file name without extension.

## Parameters
| Parameter | Meaning |
|---|---|
| `index` | Control index of the running time steps. |
| `-no` | Suppress the output. |
| `-separate_index` | One new file per control index, named `<base>_<index>.plt` with four digits. |
| `-separate_sequential` | One new file per print, named `<base>_<counter>.plt` with four digits starting at 0000. |
| `-mesh` | Write the mesh block in the base file on this print. |
| nonnegative integer | 0-based eigen mode index; must be less than the number of `control_eigen_values` entries. |
| `-yes` or other token | Append to `<base>.plt`; first print of the run truncates. |

## Example
Two control indices writing to the same base file; the first print truncates any old `<base>.plt` and later prints append zones:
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
control_timestep 0 0.1 0.2
control_timestep 12 0.1 0.3
control_print_tecplot 0 -yes
control_print_tecplot 12 -yes
end_data
```
The run writes `<base>.plt` with one zone per print of both indices, at increasing times.

## Output
A new file (a separate mode or the first base-file print of a run) begins with `TITLE`, `VARIABLES` and - when the dimension is above 1 - the mesh coordinates and connectivity. A zone appended without a mesh block omits the coordinates and uses `D=(1,2,FECONNECT)` in 2D or `D=(1,2,3,FECONNECT)` in 3D to share the connectivity of the first zone. Each zone starts with `ZONE T="t=<time>"`: in 1D it is `F=POINT` with `I=<nodes>`; in 2D and 3D it is `F=FEPOINT` with `N=<nodes>`, `E=<elements>` and `ET=QUADRILATERAL` or `ET=BRICK`.

The mesh block is written for a new file, for the `-mesh` value, and after the mesh changes. In a mesh block the coordinates are the stored node coordinates plus the displacement when `materi_displacement` is active; a nonnegative eigen mode value adds the eigen mode displacement. The variables are `x`, `y`, `z` up to `ndim`, then, when primary unknowns are declared, a placeholder `mesh` column, the primary unknowns, their eigen mode columns and the `post_calcul` fields.

Supported element types are:

| Element | Nodes written as |
|---|---|
| `-bar2` | 2 nodes: 0 1 |
| `-bar3` | 2 nodes: 0 2 |
| `-bar4` | 2 nodes: 0 3 |
| `-tria3` | 4 nodes: 0 0 1 2 |
| `-quad4` | 4 nodes: 0 1 3 2 |
| `-quad9` | 4 nodes: 0 2 8 6 |
| `-quad16` | 4 nodes: 0 3 15 12 |
| `-tet4` | 8 nodes: 0 0 0 0 1 1 2 3 |
| `-hex8` | 8 nodes: 0 1 3 2 4 5 7 6 |
| `-hex27` | 8 nodes: 0 2 8 6 18 20 26 24 |
| `-hex64` | 8 nodes: 0 3 15 12 48 51 63 60 |

Any other element type prints an error and stops the run with a fatal exit status.

## Notes
The record metadata is defined in `db_records.cc` `db_records_initialize()`: type `INTEGER`, length 1, class `CONTROL`, no required parent. The reader is `print_te.cc` `print_tecplot()`, called from `top.cc` when the value is not `-no`, and from `miscel.cc` `exit_tn()` for [print_tecplot_calculation](print_tecplot_calculation.md). The file modes use the print-state fields in `print_state.h` (`tecplot_started`, `tecplot_sequential`, `tecplot_printed`, `tecplot_time`).

The internal record `control_print_tecplot_mesh` marks that the mesh block was written; `mesh.cc` `mesh_has_changed()` deletes it when the mesh changes. The `-mesh` value and a new file set it through the same path.

The separate end-of-run print of [print_tecplot_calculation](print_tecplot_calculation.md) appends to `<base>.plt` and skips the zone when the current time is already in the file; it is off unless set to `-yes`, as recorded in `PRINT-CALC-DEFAULT` of `DIVERGENCES-PROFESSIONAL.md`.

## Differences with the Professional version
No behavioural difference from the Professional is known. [`VTK-TECPLOT-NAMES`](../DIVERGENCES-PROFESSIONAL.md) records that the file names follow the Professional and differ from the manual. [`PRINT-CALC-DEFAULT`](../DIVERGENCES-PROFESSIONAL.md) records the end-of-run default of `print_tecplot_calculation`, which is `-no` in both programs.

## See also
[control_print_vtk](control_print_vtk.md), [print_tecplot_calculation](print_tecplot_calculation.md), [control_timestep](control_timestep.md)
