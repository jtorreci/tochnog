# print_gmsh_dummy

Sets the default for the dummy point elements that every gmsh file writes in
its nodes.

**Status:** complete

## Description

`print_gmsh_dummy` is the global default of the record
`control_print_gmsh_dummy <index> <switch>`; a control record for the index
of a `control_print_gmsh` print overrules it for that print. It applies to
every gmsh file, including the file of
[print_gmsh_calculation](print_gmsh_calculation.md).

With `-yes` the writer `print_gmsh()` (`print_gm.cc`) adds one dummy point
element (gmsh element type 15) per node to the `$Elements` block, and counts
them in the `$Elements` header. Gmsh stores a nodal vector field on elements,
so a mesh without an element touching a node cannot display a vector at that
node; the point elements supply that element. The point element of node `n`
has the id (highest element number used in the file + `n`), the two tags
1234 (physical) and 1 (elementary), and node `n`. Only nodes that are active
in the model get one.

With `-no` no point elements are written and the `$Elements` header counts
one entry fewer per node.

## Syntax

```
print_gmsh_dummy -yes
print_gmsh_dummy -no
```

The record is global and takes no index. With a control record:

```
control_print_gmsh_dummy <index> -no
```

The index is the one of the `control_print_gmsh` record whose prints are
steered; the control record has no effect on the end-of-run file, because
that print runs with control index -1.

## Parameters

| Parameter | Meaning |
| --- | --- |
| `-yes` | Write a dummy point element in every active node (default). |
| `-no` | Write no dummy point elements. |

## Example

The same elastic model, with the dummy point elements switched off:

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
control_print_gmsh 0 -yes
print_gmsh_dummy -no
end_data
```

Look at the `$Elements` block of `example1.msh`: it says `$Elements` `1` and
holds the single `-quad4` line; with the default `-yes` the block would hold
five lines, the quad4 and one `15 2 1234 1` line per node with ids 2 to 5.

## Notes

- The gmsh file records the point elements once, together with the mesh, so
  the switch acts on the first print into a file.
- `control_print_gmsh_dummy` is accepted at input without a
  `control_print_gmsh` record, but it only has an effect on a gmsh print.

## Differences with the Professional version

No known differences. The dummy element ids (highest element number + node
number) and the tags 1234 and 1 follow the Professional.

## See also

- [control_print_gmsh](control_print_gmsh.md)
- [print_gmsh_node_type](print_gmsh_node_type.md)
- [print_gmsh_calculation](print_gmsh_calculation.md)

## History

The switch and the dummy point elements were added together with the gmsh
writer; the ids were checked against the Professional layout (`C27`).
