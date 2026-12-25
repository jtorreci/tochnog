# post_count

Counts the active indices of a list of data items in the output record `post_count_result`.

**Status:** complete

## Description

`post_count` takes a list of data item names and counts, for each item, how
many of its indices are active. The counts are written to
[post_count_result](post_count_result.md), in the same order as the listed
items. `post_count_data_volume()` in `post.cc` does the counting at every
post evaluation, so the counts follow the mesh and the records as the
calculation advances.

## Syntax

```
post_count <data_item_0> <data_item_1> ...
```

## Parameters

| Parameter | Meaning |
| --- | --- |
| `data_item` | Name of a data item whose active indices are counted, written with the leading minus as in the input file: `-element`, `-node`, `-geometry_point`. Any number of names. |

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

The database line is `post_count_result 1 4 1`: one element, four nodes and
one geometry point; the three targets read the three values.

## Output

`post_count_result` holds one integer per listed data item, in the order of
the list. See [post_count_result](post_count_result.md).

## Notes

- The count of an item is the number of its active indices, from index 0 up
  to its highest index, as `db_active_index()` reports them.
- `post_count` has no index: there is one list per run.
- The counts are recomputed at every step close (unless
  [post_apply](post_apply.md) is `-no`), so a data item that is created
  during the run is counted from then on.
- On the three-element test model
  `validation-suite/test-2026/post_count_data1.dat` the list
  `-element -node -geometry_point` gives `3 8 1`, as the Professional gives.

## Differences with the Professional version

No known differences.

## See also

- [post_count_result](post_count_result.md)
- [post_apply](post_apply.md)
