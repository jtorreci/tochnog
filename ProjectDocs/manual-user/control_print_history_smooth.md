# control_print_history_smooth

`control_print_history_smooth` writes moving-average copies of the history values written by `control_print_history` at the same control index.

**Status:** complete

## Description
For each data item (triple) of the `control_print_history` record the routine keeps the last values in a ring buffer and writes their mean to a separate history file whose name starts with `smooth_`. Use it to filter high-frequency noise from a time series such as a stress, a displacement or a void ratio.

The window size is an integer list, one value per data item. When fewer window values are given than items, the first window applies to all items. A window below 1 is raised to 1 and one above `DATA_ITEM_SIZE` is clamped to `DATA_ITEM_SIZE`. Near the start, when fewer values than the window are available, the mean of the available values is written. An integer source record gets no smoothed file. The time column uses the same relative-time shift as the raw file.

## Syntax
```
control_print_history_smooth  <index>  <window_0> <window_1> ...
```
`<index>` is the control index of the `control_print_history` record whose triples are smoothed.

## Parameters
| Parameter | Meaning |
| --- | --- |
| `index` | Integer control index of the matching `control_print_history` record. |
| `window_i` | Integer moving-average window for data item i. If fewer values are given than items, the first value applies to all; values are clamped to the range 1 to `DATA_ITEM_SIZE`. |

## Example
The one-dimensional model writes the element value 1, the current time, the element group, the time step, the node coordinate, the velocity at node 2 and a post point value. With window 2 the routine writes `smooth_` files for the real records and skips the integer records, such as `element_1_1` (no `smooth_element_1_1.his`).
```tochnog
echo -no
number_of_space_dimensions 1
materi_velocity
materi_displacement
materi_stress
end_initia
node  1  0
node  2  1
element  1  -bar2 1 2
element_group  1  0
group_type  0  -materi
group_materi_elasti_young  0  1
group_materi_memory  0  -total
bounda_dof  1  1 -velx
bounda_dof  2  2 -velx
bounda_time  2  0 0.1 100 0.1
control_timestep  20  0.1 0.2
control_print_history  20  -element 1 1 -time_current 0 0 -element_group 1 0 -dtime 0 0 -node 2 0 -node_dof 2 -velx -post_point_dof 0 -velx
post_point  0  0.5
control_print_history_smooth  20  2
end_data
```

## Output
One file per real data item, with the name of the [control_print_history](control_print_history.md) file prefixed with `smooth_`:

- `-node_dof 1 -velx` writes `smooth_node_dof_1_velx.his`.
- `-node 2 0` writes `smooth_node_2_0.his` (or `smooth_node_2.his` for a length-1 record in 1D).

Each line is `<time> <averaged value>` in `%.12e`; the first value equals the raw value, and later values are the mean of the last `window` samples. Integer records get no smoothed file.

## Notes
Record metadata is defined in `db_records.cc` `db_records_initialize()`: `control_print_history_smooth` is an `INTEGER` variable-length list of `DATA_ITEM_SIZE` values, class `CONTROL`, with `data_required` set to `CONTROL_PRINT_HISTORY`.

`top.cc` calls `print_hi.cc` `print_history_smooth()` directly after `print_history()` when `control_print_history_smooth` is active at the same index, passing the same triple list. `print_history_smooth()` reads the windows with `db_get_vec_if_exists<long int>( CONTROL_PRINT_HISTORY_SMOOTH, icontrol )`, selects the per-item or first window, clamps it, and keeps ring buffers (`smooth_buf`, `smooth_count`, `smooth_n` in `print_state.h`). It skips records whose type is `INTEGER`, ignores the factor of [control_print_history_factor](control_print_history_factor.md), applies the relative time of [control_print_history_relative_time](control_print_history_relative_time.md), and appends each line with `print_history_line()` using the `smooth_` prefix from `print_history_filename()`.

## Differences with the Professional version
None known.

## See also
[control_print_history](control_print_history.md), [control_print_history_factor](control_print_history_factor.md), [control_print_history_relative_time](control_print_history_relative_time.md)

## History
Implemented 2026-08-12.
