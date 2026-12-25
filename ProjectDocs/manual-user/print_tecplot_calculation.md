# print_tecplot_calculation

Appends a zone with the final state of the calculation to the tecplot file at
the end of the run.

**Status:** complete

## Description

`print_tecplot_calculation -yes` makes the program call `print_tecplot()`
once more when a run ends normally. The call is made in `exit_tn()`
(`miscel.cc`) with the end-of-calculation flag set, so the target file is the
plain tecplot file of the run, `<base>.plt` (`excavation.dat` gives
`excavation.plt`).

If that file does not exist yet, this call creates it with the `TITLE` and
`VARIABLES` header, the mesh (nodal coordinates and element connectivity) and
the final values. If a `control_print_tecplot` print has already created the
file, one `ZONE` with the final state is appended. When the file already
holds a zone at the current time, the end-of-run call does nothing, so the
final state is not stored twice.

The switch needs no `control_print_tecplot` record. The values written are
the nodal coordinates (with the displacement added when `materi_displacement`
is active), the primary dofs and the `post_calcul` results, as in the
`control_print_tecplot` file.

The default is `-no`.

## Syntax

```
print_tecplot_calculation -yes
print_tecplot_calculation -no
```

The record is global and takes no index. The single value is the switch:
`-yes` writes the final zone, `-no` (the default) does not.

## Parameters

| Parameter | Meaning |
| --- | --- |
| `-yes` | Write the final state into `<base>.plt` at the end of the run. |
| `-no` | Write nothing at the end of the run (default). |

## Example

A complete elastic model with the tecplot calculation switch:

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
group_materi_elasti_young 0 1
group_materi_elasti_poisson 0 0
group_materi_memory 0 -total_linear
bounda_dof 0 1 -velx
bounda_dof 1 3 -velx
bounda_dof 2 1 -vely
bounda_dof 3 2 -vely
bounda_time 0 0 0 1 0
bounda_time 1 0 0 1 0
bounda_time 2 0 0 1 0
bounda_time 3 0 0 1 0
control_timestep 0 1 1
print_tecplot_calculation -yes
end_data
```

The run writes `example1.plt` with one `ZONE T="t=1"` holding the four nodes,
the element connectivity `1 2 4 3` and the dof columns.

## Output

`<base>.plt`: the tecplot file of the run; its header variables, zone format
and connectivity rules are described on
[control_print_tecplot](control_print_tecplot.md).

## Notes

- The zone holds the full column list of the file header: coordinates, the
  primary dofs in `dof_label` order and the `post_calcul` values.
- The separate files of `control_print_tecplot -separate_index` and
  `-separate_sequential` are not touched by this switch.

## Differences with the Professional version

- **Default switch** (`PRINT-CALC-DEFAULT`): the Professional manual gives
  `-yes` as the default; the GNU default is `-no`. The Professional binary
  also writes the file only with `-yes`, so the GNU matches the binary and
  differs from the manual (class A, project-owner decision). Index:
  [DIVERGENCES-PROFESSIONAL.md](../DIVERGENCES-PROFESSIONAL.md).
- The file name `<base>.plt` follows the Professional (row
  `VTK-TECPLOT-NAMES`); the zone layout is that of the GNU tecplot writer.

## See also

- [control_print_tecplot](control_print_tecplot.md)
- [print_vtk_calculation](print_vtk_calculation.md)
- [print_gmsh_calculation](print_gmsh_calculation.md)

## History

The end-of-run tecplot switch is part of the global print defaults of the
tecplot writer. The `-no` default follows the Professional binary by
project-owner decision.
