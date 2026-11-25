# control_print_history

## Description

`control_print_history` writes the time history of selected database
values: at every step of the control index it appends one line
`time value` to one file per selected value. Use it to plot the
evolution of a displacement, a stress, a point value or a force.

## Uso

```
control_print_history 20 -node_dof 4 -disy -post_point_dof 0 -sigyy -node 2 0
```

## Parámetros

| Parameter | Meaning |
|-----------|---------|
| `20`      | Index of the control record. Must match an active `control_timestep`. |
| triples   | `-<record> <index> <item>`: the record name, its index, and the item, either a dof label (`-disy`) or the number of the value in the record (`0` is the first). |

## Output

One file per triple, named as in the Professional 02-08-2026:

- `<record>_<index>_<item>.his`: `-node_dof 4 -disy` ->
  `node_dof_4_disy.his`, `-post_point_dof 0 -sigyy` ->
  `post_point_dof_0_sigyy.his`, `-node 2 0` -> `node_2_0.his`,
  `-post_element_force_result 0 0` -> `post_element_force_result_0_0.his`.
- The index is left out for a record without index
  (`-time_current 0 0` -> `time_current.his`), and the number for a record
  of length 1 (`-element_group 1 0` -> `element_group_1.his`; `-node 2 0`
  in 1D -> `node_2.his`).

Each line is `time value` in `%.12e`
(`1.000000000000e-01 2.000000000000e+02`); an integer record is written
as a real number. The files are appended to, also across runs: remove old
`.his` files before a new run. Related records:
[`control_print_history_factor`](control_print_history_factor.md),
[`control_print_history_relative_time`](control_print_history_relative_time.md),
[`control_print_history_smooth`](control_print_history_smooth.md). The
history is not gated by `control_print_frequency_*`.

## Example

```
control_timestep        20  0.1 0.2
control_print_history   20  -node_dof 2 -velx -time_current 0 0
```

Produces `node_dof_2_velx.his` and `time_current.his` with two lines each.
Test `test-2026/control_print_history_names1`: the files are byte-equal
to the Professional output of the same input.

## Differences with the Professional version

- **File names and format** (BACKLOG C90, closed 2026-11-25 by following
  the Professional). Before, the GNU wrote `<item><index>.his` (`disy0.his`,
  `00.his`) in the short `%g` format, so `-element 1 0` and
  `-element_group 1 0` shared one file. Index:
  [DIVERGENCES-PROFESSIONAL.md](../DIVERGENCES-PROFESSIONAL.md).
