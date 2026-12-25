# print_vtk_group

Writes the element group of every cell into the vtk files as the cell field
`element_group`.

**Status:** complete

## Description

`print_vtk_group` is a global switch read by `print_vtk()` (`print_vt.cc`)
when it writes the files of `control_print_vtk` and the end-of-run file of
[print_vtk_calculation](print_vtk_calculation.md). There is no per-control
record: the switch applies to every vtk file of the run.

With `-yes` (the default) the writer adds a `CELL_DATA` block at the end of
the file: `CELL_DATA <number of cells>`, then `SCALARS element_group int`
with `LOOKUP_TABLE default` and one value per cell. The value is the
`element_group` record of that element, or 0 when the element has no
`element_group` record. A post-processor such as ParaView can use the field
to filter the mesh by group with a Threshold on `element_group`.

With `-no` the whole `CELL_DATA` block is absent.

The field follows the cells written: the writer walks the same cell list for
`CELLS`, `CELL_TYPES` and `CELL_DATA`, so `control_print_vtk_empty -no`, which
leaves the empty elements out of the cell list, also leaves them out of the
cell values and of the cell count.

## Syntax

```
print_vtk_group -yes
print_vtk_group -no
```

The record is global and takes no index; the single value is the switch.
`-yes` writes the cell field (default), `-no` omits it.

## Parameters

| Parameter | Meaning |
| --- | --- |
| `-yes` | Write the `element_group` cell field (default). |
| `-no` | Write no `element_group` cell field. |

## Example

The same elastic model with the group cell field switched off:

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
print_vtk_group -no
end_data
```

Look at the end of `example1.vtk`: the file stops after the `POINT_DATA`
fields and contains no `CELL_DATA` block. With the default `-yes` the last
lines are `CELL_DATA 1`, `SCALARS element_group int`, `LOOKUP_TABLE default`
and the value `0` of the element.

## Output

The cell field of the vtk file:

```
CELL_DATA <number of cells>

SCALARS element_group int
LOOKUP_TABLE default
<group of cell 1>
...
```

one line per written cell, in the order of the `CELLS` block.

## Notes

- A model whose elements have no `element_group` record still gets the field,
  with 0 for every cell.
- The number of cells in the `CELL_DATA` header equals the number of cells of
  the `CELLS` and `CELL_TYPES` blocks.

## Differences with the Professional version

- **Switch `-no`** (row `VTK-GROUP-NO`, class D): the GNU leaves the
  `element_group` cell field out with `-no`, as the manual states. The
  Professional binary ignores `-no` and writes the field regardless. Index:
  [DIVERGENCES-PROFESSIONAL.md](../DIVERGENCES-PROFESSIONAL.md).

## See also

- [control_print_vtk](control_print_vtk.md)
- [control_print_vtk_empty](control_print_vtk_empty.md)
- [print_vtk_coord](print_vtk_coord.md)
- [print_vtk_node_type](print_vtk_node_type.md)

## History

The `element_group` cell field and the switch were added together to the vtk
writer; earlier vtk files of the GNU had no cell field.
