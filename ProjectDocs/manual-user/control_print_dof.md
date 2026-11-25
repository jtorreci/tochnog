# control_print_dof

## Description

`control_print_dof` prints the values of the primary dofs together with
the coordinates at which they hold. It is the low-level companion of the
format-based outputs (`control_print_tabular`, `control_print_vtk`, ...):
plain ASCII files with one `x y z <dof>` line per node, one file per dof
component, useful for external post-processing or quick inspection.

The coordinates are also written to one file per direction (`coord_0.*`,
`coord_1.*`, ...).

## Uso

Place it in the data part, with the same `icontrol` index as the
`control_timestep` record:

```
control_print_dof 20 -separate_index
```

## Parámetros

| Parameter | Meaning |
|-----------|---------|
| `20`      | Index of the control record. Must match an active `control_timestep`. |
| switch    | `-separate_index`: suffix `.<index>` (`disx.20`). `-separate_sequential`: suffix `.0`, `.1`, ... one per print (`disx.0`, `disx.1`). `-yes` (GNU only, the Professional rejects it): as `-separate_index`. |

## Output

- `<dof>.<suffix>` — one file per dof component (`disx.20`, `disy.20`,
  `temp.20`, `sigxx.20`, ...), one line per node:
  `x y z <dof_value> <node_number>` (only `x` in 1D, `x y` in 2D,
  `x y z` in 3D), every number in `%.12e`
  (`0.000000000000e+00 1.000000000000e+00 1.000000000000e-01 3`). The
  node number column is written by the companion record
  [`control_print_dof_id`](control_print_dof_id.md), which defaults to
  `-yes`; with `control_print_dof_id ... -no` the lines are
  `x y z <dof_value> ` (with a trailing space, as the Professional).
- `coord_<idim>.<suffix>` — one file per direction (`coord_0.20`,
  `coord_1.20`), same line layout with the coordinate as the value.

Every print rewrites its files: a `-separate_index` file holds the state
of the last print of that index; use `-separate_sequential` for a time
series (one set of files per print). Vectors are printed per component
(`velx`, `vely`, ...), matrices (stress) per Voigt component (`sigxx`,
`sigyy`, `sigzz`, `sigxy`, `sigxz`, `sigyz`); only the dof values, not
their derivatives. Other prints with a `-separate_index` switch
(`control_print_dof_line`, `control_print_node`) use the same `<dof>.<index>`
names: give them different indices.

## Example

```
control_print_dof               20  -separate_index
control_timestep                20  0.001 0.04
```

Produces `velx.20`, `vely.20`, `sigxx.20`, ... with the
`x y <dof_value> <node_number>` lines of the last time step of index 20,
and `coord_0.20`, `coord_1.20` with the coordinates.

## Differences with the Professional version

- **File layout** (BACKLOG C26, closed 2026-11-25 by following the
  Professional): the files are byte-equal to the Professional 02-08-2026
  (test `test-2026/control_print_dof_files1`). Before, the GNU wrote one
  appended `dof.<suffix>` with every component in `%g` and one
  `coord.<suffix>`.
- **`control_print_dof_id` default** (row DOF-ID-DEFAULT, class D): the
  GNU follows the manual (`-yes`, node column); the Professional writes no
  node column without the record. Index:
  [DIVERGENCES-PROFESSIONAL.md](../DIVERGENCES-PROFESSIONAL.md).
