# control_repeat_save_calculate

Computes the average and the variance of the data saved by `control_repeat_save` when a `control_repeat` loop has finished.

**Status:** complete

## Description

`control_repeat_save_calculate` switches on the statistical analysis of the values that `control_repeat_save` collected during a repeat loop. When the repeat counter of `control_repeat` reaches zero, the routine `control_repeat_save_calculate()` in `repeat.cc`, called from `repeat()`, reads all saved values and writes the average and the population variance of every saved data item.

Use it to obtain the mean and the variance of a sampled quantity directly in Tochnog, without external post-processing.

The record is read at the control index of the `control_repeat` record. It requires `control_repeat_save` at the same index, because the number of saved data items is taken from that record.

## Syntax

```
control_repeat_save_calculate index switch
```

`index` is the control index of the `control_repeat` and `control_repeat_save` records. `switch` is written `-yes`.

`control_repeat_save_calculate` is an INTEGER record of one value, as `db_records_initialize()` in `db_records.cc` defines it.

## Parameters

| Parameter | Meaning |
|---|---|
| `index` | Control index. It must be the index of the `control_repeat` record. |
| `switch` | `-yes`. |

## Example

```tochnog
(
Repeat the first control index three times, save two data items and
compute their average and variance.
)
echo -no
number_of_space_dimensions 2
materi_velocity
materi_displacement
materi_stress
materi_strain_elasti
end_initia
node 1 0 0
node 2 1 0
node 3 0 1
node 4 1 1
element 1 -quad4 1 2 3 4
group_type 0 -materi
group_materi_memory 0 -total_linear
group_materi_elasti_young 0 1000.
group_materi_elasti_poisson 0 0.3
geometry_line 1 0 0 1 0 0.01
geometry_line 2 0 0 0 1 0.01
geometry_line 3 0 1 1 1 0.01
bounda_dof 0 -geometry_line 1 -vely
bounda_dof 1 -geometry_line 2 -velx
bounda_dof 2 -geometry_line 3 -vely
bounda_time 2 0 0 1 0.02
post_point 0 0.5 0.5
control_timestep 10 0.05 0.05
control_repeat 20 3 10
control_repeat_save 20 -post_point_dof 0 -vely -time_current 0 0
control_repeat_save_calculate 20 -yes
target_item 1 -repeat_calculate_result 0 0
target_value 1 0.001 1.e-9
check_combination -no
end_data
```

The three saved velocities are 0.0005, 0.001 and 0.0015; the target checks their average 0.001. Index 1 of `repeat_calculate_result` holds the average 0.1 and the variance 0.0016667 of the saved times.

## Output

`repeat_calculate_result` (DOUBLE PRECISION, two values per index, as `db_records_initialize()` in `db_records.cc` defines it), written at the end of the repeat:

- Index `j` belongs to the `j`-th triplet of `control_repeat_save`, counted from 0.
- Value 0 is the average over all repeats.
- Value 1 is the variance: the sum of the squared deviations from the average, divided by the number of repeats.

Nothing is written when the control index has no `control_repeat_save` record or when no value was saved.

## Notes

- The value of the record is not read: the presence of the record at the control index enables the calculation. `-yes` is the form the manuals write.

## Differences with the Professional version

No known differences.

## See also

- [control_repeat_save](control_repeat_save.md)
