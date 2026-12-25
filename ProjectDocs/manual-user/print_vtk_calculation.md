# print_vtk_calculation

Writes an extra vtk file with the final state of the calculation at the end of the run.

**Status:** complete

## Description

`print_vtk_calculation -yes` makes the program write one more vtk file when a
run ends normally. The write happens in `exit_tn()` (`miscel.cc`), after the
last time step, so the file holds the final state of the model. The name is
`<base>.vtk`, where `<base>` is the input file name without `.dat`: the input
`excavation.dat` gives `excavation.vtk`. An old file of that name is
overwritten.

The switch needs no `control_print_vtk` record. The file is produced by
`print_vtk()` in `print_vt.cc` with control index -1, so only the global
records (`print_vtk_coord`, `print_vtk_group`, `print_vtk_node_type`) set its
content; the per-control records `control_print_vtk_*` do not apply.

The default is `-no`: without the record the end of the run writes no vtk
file.

## Syntax

```
print_vtk_calculation -yes
print_vtk_calculation -no
```

The record is global and takes no index. The single value is the switch:
`-yes` writes the file, `-no` (the default) writes nothing.

## Parameters

| Parameter | Meaning |
| --- | --- |
| `-yes` | Write `<base>.vtk` at the end of the run with the final state. |
| `-no` | Write no file at the end of the run (default). |

## Example

A complete elastic model that asks for the end-of-run vtk file:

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
print_vtk_calculation -yes
end_data
```

The run writes `example1.vtk` next to the input file: `POINTS 4 double`, one
quad4 cell, and the point fields of the final state.

## Output

`<base>.vtk`: the file that `print_vtk()` writes for a `control_print_vtk`
record, at the last computed time; see [control_print_vtk](control_print_vtk.md)
for the blocks. A `-separate_index` or `-separate_sequential` variant of
`control_print_vtk` is not involved: the end-of-run file always has the plain
`<base>.vtk` name.

## Notes

- The file is also written when the input has no `control_print_vtk` record
  at all; that is the usual way to get a single state at the end of a run.
- `print_vtk_coord -no` removes the `VECTORS coord` point field from this file
  too, because the global record is read when the end-of-run file is written.

## Differences with the Professional version

- **Default switch** (`PRINT-CALC-DEFAULT`): the Professional manual gives
  `-yes` as the default; the GNU default is `-no`. The Professional binary
  writes the file only with an explicit `-yes`, so the GNU matches the binary
  and differs from the manual (class A, project-owner decision). Index:
  [DIVERGENCES-PROFESSIONAL.md](../DIVERGENCES-PROFESSIONAL.md).
- The file name `<base>.vtk` and the file layout are those of the GNU vtk
  writer; the layout differences listed on
  [control_print_vtk](control_print_vtk.md) apply to this file as well.

## See also

- [control_print_vtk](control_print_vtk.md)
- [print_vtk_coord](print_vtk_coord.md)
- [print_vtk_group](print_vtk_group.md)
- [print_vtk_node_type](print_vtk_node_type.md)
- [print_gmsh_calculation](print_gmsh_calculation.md)
- [print_tecplot_calculation](print_tecplot_calculation.md)

## History

The `-no` default follows the Professional binary by project-owner decision;
earlier the GNU followed the manual and wrote the file by default. The
`<base>.vtk` file name was aligned with the Professional (`C99`).
