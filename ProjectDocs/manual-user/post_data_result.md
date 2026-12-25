# post_data_result

Output record of `post_data`: the weighted sum at the index of that record.

**Status:** complete

## Description

`post_data_result` holds the sum that [post_data](post_data.md) defines, one
value per index. `post_count_data_volume()` in `post.cc` writes it at every
post evaluation. It is an output record, not an input; it can be read with
`target_item` and `control_print`.

## Syntax

```
post_data_result <index> <result>
```

## Parameters

| Parameter | Meaning |
| --- | --- |
| `index` | Index of the `post_data` and `post_data_factor` records. |
| `result` | Sum of the entries of `post_data`, each multiplied by its factor of `post_data_factor`. |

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

The line `target_item 0 -post_data_result 0 0` checks the single member of
the record: 2*1 + 3*1 = 5.

## Notes

- The record holds one value and has the index of the `post_data` record.
- The record is not created when the `post_data` at that index is absent or
  when [post_apply](post_apply.md) is `-no`.

## Differences with the Professional version

No known differences.

## See also

- [post_data](post_data.md)
- [post_data_factor](post_data_factor.md)
- [post_apply](post_apply.md)
