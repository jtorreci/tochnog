# post_count_result

Output record of `post_count`: one count per listed data item.

**Status:** complete

## Description

`post_count_result` is written by `post_count_data_volume()` in `post.cc`
whenever a [post_count](post_count.md) record is present. It holds one
integer per data item of `post_count`, in the same order. It is an output
record, not an input; it can be read with `target_item` and `control_print`.

## Syntax

```
post_count_result <count_0> <count_1> ...
```

## Parameters

| Parameter | Meaning |
| --- | --- |
| `count_n` | Number of active indices of the n-th data item of `post_count`. |

## Example

The base model with one geometry point and the three-item count:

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
geometry_point 1 0.5 0.5 1.e-4
post_count -element -node -geometry_point
control_timestep 0 1 1
target_item 0 -post_count_result 0 0
target_value 0 1 0.
target_item 1 -post_count_result 0 1
target_value 1 4 0.
target_item 2 -post_count_result 0 2
target_value 2 1 0.
end_data
```

The database line `post_count_result 1 4 1` gives one element, four nodes and
one geometry point; each `target_item` reads one member of the record.

## Notes

- The record has no index: `target_item` and `control_print` address it at
  index 0, and the member number (0, 1, 2, ...) selects the data item of the
  list.
- The record is not created when `post_count` is absent or when
  [post_apply](post_apply.md) is `-no`.

## Differences with the Professional version

No known differences.

## See also

- [post_count](post_count.md)
- [post_apply](post_apply.md)
