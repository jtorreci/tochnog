# post_data

Sums selected data item entries, each with a factor, into the output record `post_data_result`.

**Status:** complete

## Description

`post_data` lists triplets of a data item name, an index and an entry, and
forms the weighted sum of those entries with the factors of
[post_data_factor](post_data_factor.md) at the same index. The sum is written
to [post_data_result](post_data_result.md) at the same index.
`post_count_data_volume()` in `post.cc` evaluates the sum at every post
evaluation.

The entry is a position in the record, counted from 0, or, for a DOUBLE
PRECISION data item, a negative dof label such as `-velx`. The label is
mapped through `dof_label` by `data_item_value()` in `bounda.cc`. For an
INTEGER data item only a position is used; a dof label gives no value. A
term whose item or index is not active contributes 0.

Without a `post_data_factor` at the same index every factor is 1.

## Syntax

```
post_data <index> <data_item_0> <item_index_0> <entry_0> ...
```

## Parameters

| Parameter | Meaning |
| --- | --- |
| `index` | Index of the `post_data` and `post_data_result` records. |
| `data_item` | Data item to read, written with the leading minus as in the input file, for example `-node_dof`. |
| `item_index` | Index of that data item, for example a node number for `-node_dof`. |
| `entry` | Position in the record from 0, or a negative dof label for a DOUBLE PRECISION item. |

## Example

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
bounda_time 3 1.
post_data 0 -node_dof 2 1 -node_dof 2 3
post_data_factor 0 2. 3.
control_timestep 0 1 1
target_item 0 -post_data_result 0 0
target_value 0 5. 1.e-9
end_data
```

At the end of the step node 2 has `vely` 1 and `disy` 1 in `node_dof`, so the
weighted sum is 2*1 + 3*1 = 5; the target reads `post_data_result 0`.

## Output

`post_data_result` at the index of the `post_data` record, one value. See
[post_data_result](post_data_result.md).

## Notes

- The number of values after the index must be a multiple of three.
  Otherwise the run stops with `Error detected for data item : post_data`
  and `Error detected for record : <index>`.
- The index of `post_data` is the index of the result, so several sums can be
  defined side by side.
- A `post_data` record whose index has a shorter `post_data_factor` stops the
  run; see [post_data_factor](post_data_factor.md).
- On the three-element test model
  `validation-suite/test-2026/post_count_data1.dat`,
  `post_data 0 -node 2 0 -node 3 0 -node_dof 4 0` with
  `post_data_factor 0 1. 2. 10.` gives 6 in `post_data_result 0`, as the
  Professional gives.

## Differences with the Professional version

No known differences.

## See also

- [post_data_factor](post_data_factor.md)
- [post_data_result](post_data_result.md)
- [post_apply](post_apply.md)
