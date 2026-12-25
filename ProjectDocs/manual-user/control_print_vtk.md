# control_print_vtk

`control_print_vtk` writes the calculation results as a legacy ASCII VTK unstructured grid at the time steps of its control index.

**Status:** complete

## Description
The output is a legacy VTK 2.0 file for ParaView: an unstructured grid with the mesh points, the element connectivity and cell types, point data fields and cell data. The record chooses the file name mode. The detailed content is selected by the companion `control_print_vtk_*` records of the same index and by the global `print_vtk_*` defaults.

## Syntax
```
control_print_vtk  index  switch
```
`index` is the control index of a [control_timestep](control_timestep.md) record; the print runs at its time steps. The second field selects the file:

| Value | Meaning |
|---|---|
| `-no` | Write nothing. |
| `-separate_index` | Write `<base>_<index>.vtk`, with the control index in three digits. The file is overwritten at each print of that index and holds its last state. |
| `-separate_sequential` | Write `<base>_<counter>.vtk`, with a counter in four digits starting at 0 and incremented at each print. |
| `-yes` or any other value | Write `<base>.vtk`, overwritten at each print so it holds the last state. |

`<base>` is the input file name without extension. There is no `-mesh` value: the mesh blocks are part of every file.

## Parameters
| Parameter | Meaning |
|---|---|
| `index` | Control index of the running time steps. |
| `-no` | Suppress the output. |
| `-separate_index` | One file per control index, `<base>_<index>.vtk` with three digits. |
| `-separate_sequential` | One file per print, `<base>_<counter>.vtk` with four digits starting at 0000. |
| `-yes` or other token | One file `<base>.vtk`, overwritten at every print. |

## Example
Two control indices with the separate-index mode; index 0 writes `<base>_000.vtk` and index 12 writes `<base>_012.vtk`:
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
control_print_vtk 0 -separate_index
control_print_vtk 12 -separate_index
end_data
```
Each of the two files holds the last state of its own control index.

## Output
The file starts with the legacy header `# vtk DataFile Version 2.0`, the title `Calculation <base>`, `ASCII` and `DATASET UNSTRUCTURED_GRID`. It then contains:

- `POINTS <n> double`: three coordinates per node, with `0.0` for dimensions beyond `ndim`; the coordinates are selected by [control_print_vtk_node_method](control_print_vtk_node_method.md).
- `CELLS <ncells> <total>` and `CELL_TYPES <ncells>`: the element connectivity and VTK cell types.
- `POINT_DATA <n>`: written when there are primary unknowns or the coordinate vector is enabled. It holds the coordinate vector, the primary fields, the derived stress magnitudes and the `post_calcul` fields, subject to [control_print_vtk_coord](control_print_vtk_coord.md), [control_print_vtk_dof](control_print_vtk_dof.md), [control_print_vtk_dof_calcul](control_print_vtk_dof_calcul.md) and [control_print_vtk_other](control_print_vtk_other.md).
- `CELL_DATA <ncells>` with the `element_group` scalar, controlled by [print_vtk_group](print_vtk_group.md).

Elements whose `element_empty` record is `-yes` are controlled by [control_print_vtk_empty](control_print_vtk_empty.md).

Supported element types and the VTK cells written are:

| Element | VTK cell (type) |
|---|---|
| `-bar2`, `-bar3` | 2-node line (3); `-bar3` uses end nodes 0 and 2 |
| `-tria3` | 3-node triangle (5) |
| `-quad4`, `-quad9` | 4-node quad (9); `-quad9` uses corners 0, 2, 8, 6 |
| `-tet10` | 4-node tetrahedron (10), corners 0, 2, 5, 9 |
| `-hex8`, `-hex27` | 8-node hexahedron (12) |
| `-quad6`, continuum group | 6-node quadratic linear quad (30) |
| `-prism15`, continuum group | 15-node quadratic wedge (26) |
| `-prism18`, continuum group | 18-node biquadratic quadratic wedge (32) |
| `-prism12`, continuum group | 12-node quadratic linear wedge (31) |

Any other element type, and `-quad6`, `-prism15`, `-prism18` or `-prism12` in an interface group, prints `Error: illegal element type detected for CONTROL_PRINT_VTK.` and stops the run with a nonzero exit status. The counting pass that sizes the `CELLS` block rejects `-tria6` and `-tet4` as well, although the write loops have branches for them.

## Notes
The record metadata is defined in `db_records.cc` `db_records_initialize()`: type `INTEGER`, length 1, class `CONTROL`, no required parent. The reader is `print_vt.cc` `print_vtk()`, called from `top.cc` when the value is not `-no`, and from `miscel.cc` `exit_tn()` for [print_vtk_calculation](print_vtk_calculation.md). The file is opened with an output stream that truncates it, which is why the base file holds only the last print. The sequential counters live in `print_state.h` (`vtk_sequential`).

The companion records read by `print_vtk()` are [control_print_vtk_coord](control_print_vtk_coord.md), [control_print_vtk_dof](control_print_vtk_dof.md), [control_print_vtk_dof_calcul](control_print_vtk_dof_calcul.md), [control_print_vtk_empty](control_print_vtk_empty.md), [control_print_vtk_node_method](control_print_vtk_node_method.md) and [control_print_vtk_other](control_print_vtk_other.md); the globals are [print_vtk_coord](print_vtk_coord.md), [print_vtk_node_type](print_vtk_node_type.md) and [print_vtk_group](print_vtk_group.md).

The end-of-run print of [print_vtk_calculation](print_vtk_calculation.md) calls `print_vtk()` with control index -1, so it always writes `<base>.vtk`, ignores the two `-separate_*` values and uses only the global defaults; its default is `-no`, as recorded in `PRINT-CALC-DEFAULT` of `DIVERGENCES-PROFESSIONAL.md`.

## Differences with the Professional version
- The file names of `-separate_index` and `-separate_sequential` and the overwriting `-yes` base file follow the Professional and differ from the manual 6.339; see [`VTK-TECPLOT-NAMES`](../DIVERGENCES-PROFESSIONAL.md).
- A continuum `-quad6` and `-prism15` are written as native VTK cell types 30 and 26; the Professional writes a 6-node wedge for prism15 and drops quad6; see [`VTK-QUAD6-PRISM15`](../DIVERGENCES-PROFESSIONAL.md).
- `-prism18` is written as native VTK type 32; the Professional writes its 6 corners as a linear wedge; see [`VTK-PRISM18`](../DIVERGENCES-PROFESSIONAL.md).
- `-prism12` is written as native VTK type 31; the Professional drops the cell; see [`VTK-PRISM12`](../DIVERGENCES-PROFESSIONAL.md).

## See also
[control_print_vtk_coord](control_print_vtk_coord.md), [control_print_vtk_dof](control_print_vtk_dof.md), [control_print_vtk_dof_calcul](control_print_vtk_dof_calcul.md), [control_print_vtk_empty](control_print_vtk_empty.md), [control_print_vtk_node_method](control_print_vtk_node_method.md), [print_vtk_calculation](print_vtk_calculation.md), [control_print_tecplot](control_print_tecplot.md), [control_timestep](control_timestep.md)
