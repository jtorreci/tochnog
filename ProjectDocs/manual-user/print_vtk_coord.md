# print_vtk_coord

Adds the `VECTORS coord` point field, the stored node coordinates, to the vtk
files.

**Status:** complete

## Description

`print_vtk_coord` is the global default of the record
`control_print_vtk_coord <index> <switch>` for every file of `print_vtk()`
(`print_vt.cc`): the files of `control_print_vtk` and the end-of-run file of
[print_vtk_calculation](print_vtk_calculation.md). A control record at the
index of a `control_print_vtk` print overrules the global record for that
print.

With `-yes` (the default) the writer puts the point field `VECTORS coord`
into the `POINT_DATA` block of every vtk file. The field holds the stored
node coordinates, the `node` records, also when the `POINTS` block holds a
deformed mesh (see [print_vtk_node_type](print_vtk_node_type.md)).

With `-no` only that field is left out; the `POINTS` block and the other
point fields are written as usual. In a model without primary unknowns the
`POINT_DATA` line is then omitted as well, because no point data remains.

## Syntax

```
print_vtk_coord -yes
print_vtk_coord -no
```

The global record takes no index. With a control record:

```
control_print_vtk_coord <index> -no
```

The index is the one of the `control_print_vtk` record whose files are
steered. `control_print_vtk_coord` can only be combined with a
`control_print_vtk` record of the same index: the input check rejects it
otherwise (the `data_required` field of the record in `db_records.cc`).

## Parameters

| Parameter | Meaning |
| --- | --- |
| `-yes` | Write the point field `VECTORS coord` (default). |
| `-no` | Leave the `VECTORS coord` point field out. |

## Example

The same elastic model with the coordinate field switched off:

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
control_print_vtk 0 -yes
print_vtk_coord -no
end_data
```

In `example1.vtk` the `POINT_DATA 4` block starts with the first dof field
(`VECTORS materi_velocity`); the block `VECTORS coord double` that would come
first is absent. With the default `-yes` the four coordinate lines follow
that header directly after `POINTS`.

## Output

The point field of the vtk file:

```
VECTORS coord double
<x_1> <y_1> <z_1>
...
```

one line per node, in the node order of the `POINTS` block. Components beyond
`number_of_space_dimensions` are written as `0.0`.

## Notes

- The field is independent of the coordinates in `POINTS`: it always holds
  the stored `node` coordinates.
- `control_print_vtk_coord` is rejected at input unless the same index holds
  a `control_print_vtk` record; the global record needs no control record.

## Differences with the Professional version

No known differences.

## See also

- [control_print_vtk](control_print_vtk.md)
- [control_print_vtk_coord](control_print_vtk_coord.md)
- [print_vtk_node_type](print_vtk_node_type.md)
- [print_vtk_group](print_vtk_group.md)

## History

The global record is the default of `control_print_vtk_coord`; both were
measured equal to the Professional and the global form was added with the
global print defaults of the vtk writer.
