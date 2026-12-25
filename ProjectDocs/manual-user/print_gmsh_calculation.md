# print_gmsh_calculation

Adds the final state of the calculation to the gmsh file at the end of the run.

**Status:** complete

## Description

`print_gmsh_calculation -yes` makes the program call `print_gmsh()` once more
when a run ends normally. The call is made in `exit_tn()` (`miscel.cc`) with
control index -1, so the target file is the usual `<base>.msh` of this run
(`excavation.dat` gives `excavation.msh`).

When no gmsh file exists yet, this end-of-run call creates it with the mesh
(the `$MeshFormat`, `$Nodes`, `$Elements` and `$PhysicalNames` blocks) and the
final result blocks. When `control_print_gmsh -yes` has already written to
that file, the final state is appended instead, under a new `$Comments`
header and the result blocks. When the last `-yes` print already holds the
current time (the print at the last time step), the end-of-run call returns
without writing, so the final state is not stored twice.

Because the control index is -1, only the global records `print_gmsh_dummy`
and `print_gmsh_node_type` steer this print; the per-control records of
`control_print_gmsh` do not apply.

The default is `-no`.

## Syntax

```
print_gmsh_calculation -yes
print_gmsh_calculation -no
```

The record is global and takes no index. The single value is the switch:
`-yes` writes the final state, `-no` (the default) does not.

## Parameters

| Parameter | Meaning |
| --- | --- |
| `-yes` | Write the final state into `<base>.msh` at the end of the run. |
| `-no` | Write nothing at the end of the run (default). |

## Example

A complete elastic model with the gmsh calculation switch:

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
print_gmsh_calculation -yes
end_data
```

The run writes `example1.msh`: the mesh, four dummy point elements (the
default of `print_gmsh_dummy` is `-yes`) and the result blocks at time 1.

## Output

`<base>.msh`: the gmsh 2.2 file of the run; its blocks are described on
[control_print_gmsh](control_print_gmsh.md). A file of `-separate_index` or
`-separate_sequential` prints is not touched by this switch.

## Notes

- The end-of-run print is skipped when the file already contains the state of
  the current time, so a `control_print_gmsh 0 -yes` that prints at the last
  time step leaves the file unchanged.
- Set `print_gmsh_dummy -no` to leave the dummy point elements out of the
  end-of-run file too; the record is global and is read here.

## Differences with the Professional version

No known differences for the switch: both programs keep `-no` as the default
and skip the final write when the file already holds that time. The result
blocks are written by the same routine as the `control_print_gmsh` file, so
the layout differences listed for [control_print_gmsh](control_print_gmsh.md)
(row `C27-GMSH`) apply here as well.

## See also

- [control_print_gmsh](control_print_gmsh.md)
- [print_gmsh_dummy](print_gmsh_dummy.md)
- [print_gmsh_node_type](print_gmsh_node_type.md)
- [print_vtk_calculation](print_vtk_calculation.md)
- [print_tecplot_calculation](print_tecplot_calculation.md)

## History

The end-of-run gmsh switch is part of the global print defaults of the gmsh
writer; the skip of a state already printed at the final time was aligned
with the Professional when the gmsh layout was closed (`C27`).
