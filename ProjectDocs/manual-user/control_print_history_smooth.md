# control_print_history_smooth

## Description

`control_print_history_smooth` smooths the data values printed by
`control_print_history` (same `icontrol` index) by computing a moving
average of the last N values for each data value. The smoothed results are
written to separate history files whose names start with `smooth_`.

Use this to filter out high-frequency noise from time series such as
stresses, displacements or void ratio when plotting their evolution.

## Uso

Place it in the data part, with the same `icontrol` index as the
`control_print_history` record:

```
control_print_history            20  -node_dof 1 -hisv0 -node_dof 1 -sigyy
control_print_history_smooth     20  3
```

## Parámetros

| Parameter | Meaning |
|-----------|---------|
| `20`      | Index of the control record. Must match the `control_print_history` index. |
| `3`       | Window size N. One integer per data value of `control_print_history`, or a single integer that applies to all data values. |

With `3`, each data value is replaced by the average of the last 3 values
at that time step (fewer values are averaged near the start of the
calculation, where not enough data is available yet).

## Output

One history file per data value, with the name of the
`control_print_history` file prefixed with `smooth_` (as the Professional
02-08-2026):

- `smooth_<record>_<index>_<number>.his` for plain numbers
  (`-node 2 0` -> `smooth_node_2_0.his`)
- `smooth_<record>_<index>_<dofname>.his` for dof labels
  (`-node_dof 1 -hisv0` -> `smooth_node_dof_1_hisv0.his`)

Each line contains `time value` (the averaged value) in `%.12e`. An
integer record (for example `-element 1 1`) gets no smoothed file, as in
the Professional.

## Example

```
control_timestep                20  0.001 0.04
control_print_history           20  -node_dof 1 -hisv0 -node_dof 1 -sigyy
control_print_history_smooth    20  3
```

Produces `node_dof_1_hisv0.his` / `node_dof_1_sigyy.his` (raw) and
`smooth_node_dof_1_hisv0.his` / `smooth_node_dof_1_sigyy.his` (smoothed,
moving average of 3).
