# print_dof_component_loop

The per-component write loop of `control_print_dof`: every dof component is
written once per node, in its own file.

**Status:** complete

## Description

A `control_print_dof` print does not write all dofs into one file.
`print_dof()` in `print_hi.cc` walks the primary unknowns in the order of the
`dof_label` record and gives every component its own file
`<component>.<suffix>`:

- a scalar dof gets one file (`temp`);
- a vector dof (velocity, displacement) gets one file per component (`velx`,
  `vely`, `velz`);
- a matrix dof (stress, strain) gets one file per Voigt component (`sigxx`,
  `sigyy`, `sigzz`, `sigxy`, `sigxz`, `sigyz`).

In addition one file per coordinate direction, `coord_<idim>.<suffix>`, is
written. Every file holds one line per node, so each component appears
exactly once per node, and only the value of the dof itself is written, never
its derivatives.

The suffix is the control index for `-yes` and `-separate_index`, and a
running print counter for `-separate_sequential`. Each print truncates and
rewrites its files, so a `-separate_index` file holds the state of the last
print of that index; `-separate_sequential` gives one complete set of files
per print.

## Syntax

```
control_print_dof <index> -yes
control_print_dof <index> -separate_index
control_print_dof <index> -separate_sequential
```

`<index>` is the index of the control block to which the `control_print_dof`
record belongs, the same index as the `control_timestep` record of that
block; the switch selects the file suffix and the write mode. The layout applies to every
`control_print_dof` record, including the prints steered by
[control_print_dof_id](control_print_dof_id.md) and
[control_print_dof_smooth_dof](control_print_dof_smooth_dof.md).

## Parameters

| Parameter | Meaning |
| --- | --- |
| `index` | Control index of the record, the same as the `control_timestep` of that control block. |
| `-yes` | Write the files at every print of that index, suffix = control index. |
| `-separate_index` | Same file names, suffix = control index. |
| `-separate_sequential` | One complete set of files per print, suffix = print counter (0, 1, ...). |

## Example

The same elastic model with the dof files of control index 0:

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
control_print_dof 0 -separate_index
end_data
```

The run writes twelve files of four lines each: `velx.0`, `vely.0`, `disx.0`,
`disy.0`, `sigxx.0`, `sigxy.0`, `sigxz.0`, `sigyy.0`, `sigyz.0`, `sigzz.0`,
`coord_0.0` and `coord_1.0`. Look at `sigxx.0`: its four lines are the
coordinates of each node, the stress value and the node number.

## Output

`<component>.<suffix>`, one file per dof component. Each line holds the node
coordinates, the value of that component and, while
`control_print_dof_id` is `-yes` (its default), the original node number:

```
<x> <y> <value> <node>
```

with only `x` in 1D and `x y` in 2D, every number in `%.12e`. With
`control_print_dof_id -no` the line ends after the value.

`coord_<idim>.<suffix>`: one file per coordinate direction, with the same
line layout and the coordinate of that direction as the value.

## Notes

- Vector components are labelled with the dof label of the component (`velx`,
  `vely`); matrix components use the Voigt order `xx yy zz xy xz yz`.
- `control_print_dof_smooth_dof` replaces the printed value by the smoothed
  field; the node number column is not smoothed.
- A dof file holds the values of the last print of its index, because every
  print reopens the file.

## Differences with the Professional version

- The file layout is the layout of the Professional: one file per dof
  component and one per coordinate direction, with the same line format.
  Earlier the GNU wrote all components into one `dof.<index>` file; it was
  changed to the Professional layout (`C26`) and that difference is closed,
  so it has no row in the divergence index. See
  [control_print_dof](control_print_dof.md).
- `control_print_dof ... -yes` is a GNU addition; the Professional manual
  lists only `-separate_index` and `-separate_sequential`. It behaves as
  `-separate_index` (index:
  [DIVERGENCES-PROFESSIONAL.md](../DIVERGENCES-PROFESSIONAL.md)).
- The Professional manual also names results of `node_dof_calcul` records as
  content of these files; the GNU `print_dof()` writes the primary dofs only.

## See also

- [control_print_dof](control_print_dof.md)
- [control_print_dof_id](control_print_dof_id.md)
- [control_print_dof_smooth_dof](control_print_dof_smooth_dof.md)
- [control_print_dof_line](control_print_dof_line.md)

## History

The write loop used to walk every value and derivative entry of `node_dof`,
which repeated the vector and stress blocks and read past the end of the
record (`C23`); it now walks the primary unknowns as `print_vtk()` in
`print_vt.cc` does, and the frd and gmsh writers were corrected the same way
(`C24`). When the dof file layout was aligned with the Professional (`C26`),
the loop became one file per component.
