# post_data_factor

Gives the factor of each entry of `post_data` at the same index.

**Status:** complete

## Description

`post_data_factor` holds one factor per triplet of the
[post_data](post_data.md) record with the same index. `post_count_data_volume()`
in `post.cc` multiplies the n-th entry of the sum by the n-th factor. When
the record is absent every factor is 1. A record with fewer factors than
there are triplets stops the run.

## Syntax

```
post_data_factor <index> <factor_0> <factor_1> ...
```

## Parameters

| Parameter | Meaning |
| --- | --- |
| `index` | Index of the `post_data` record the factors belong to. |
| `factor_n` | Factor of the n-th `<data_item> <index> <entry>` triplet of `post_data`; default 1. |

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

Each factor belongs to one triplet: 2*1 + 3*1 = 5, which the target reads in
`post_data_result 0`.

## Notes

- If `index` has more than one entry in `post_data`, then `post_data_factor`
  with the same index needs a factor for each triplet:
  `Error: post_data_factor needs a factor for each data item of post_data.`
  followed by `Error detected for data item : post_data_factor` and
  `Error detected for record : <index>`.
- Extra factors beyond the number of triplets are ignored.
- `post_data_factor` at an index without a `post_data` is an input error:
  the default input check `input_check_required()` in `input.cc` stops the
  run, because `data_required[POST_DATA_FACTOR]` in `db_records.cc` is
  `POST_DATA`. With `check_combination -no` the run continues and
  `check_data -yes` warns instead.

## Differences with the Professional version

No known differences.

## See also

- [post_data](post_data.md)
- [post_data_result](post_data_result.md)
- [check_data](check_data.md)
