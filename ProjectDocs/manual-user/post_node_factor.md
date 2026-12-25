# post_node_factor

Multiplies the result of the `post_node` record with the same index.

**Status:** complete

## Description

`post_node_factor` scales the result of [post_node](post_node.md) at the same
index before it is written to `post_node_result`. `post()` in `post.cc` reads
the factor after the operation of `post_node`, so it multiplies the sum, the
average or the moment. Without the record the factor is 1.

## Syntax

```
post_node_factor <index> <factor>
```

## Parameters

| Parameter | Meaning |
| --- | --- |
| `index` | Index of the `post_node` record. |
| `factor` | Value multiplied with the result; default 1. |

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
post_node 0 -node_dof -sum -all
post_node_factor 0 3.
control_timestep 0 1 1
target_item 0 -post_node_result 0 1
target_value 0 6. 1.e-9
end_data
```

The sum of the y components of `node_dof` is 2; with the factor 3 the record
`post_node_result 0` holds 6 in member 1.

## Notes

- The record takes one value per index (`fixed_length` 1 in `db_records.cc`).
- `post_node_factor` at an index without a `post_node` is an input error:
  the default input check `input_check_required()` in `input.cc` stops the
  run, because `data_required[POST_NODE_FACTOR]` in `db_records.cc` is
  `POST_NODE`. With `check_combination -no` the run continues and
  `check_data -yes` warns instead.
- On `validation-suite/test-2026/post_count_data1.dat`,
  `post_node 1 -node_dof -sum -geometry_line 2` with factor 3 gives 0.6 in
  the x component of `post_node_result 1`, as the Professional gives.

## Differences with the Professional version

No known differences.

## See also

- [post_node](post_node.md)
- [check_data](check_data.md)
- [post_apply](post_apply.md)
