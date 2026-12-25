# post_group_volume_summed

Output record: the summed volume of the elements of each element group.

**Status:** complete

## Description

`post_group_volume_summed` holds the total volume of the elements of each
element group, group 0 first, with empty elements left out. It is an output
record, not an input. `post_count_data_volume()` in `post.cc` computes it
only when `post_item_requested()` in `post.cc` reports that a `target_item`
or a `control_print` names the record, as for
[post_force_edge_summed](post_force_edge_summed.md).

## Syntax

```
post_group_volume_summed <volume_group_0> <volume_group_1> ...
```

## Parameters

| Parameter | Meaning |
| --- | --- |
| `volume_group_n` | Summed `element_volume` of the non-empty elements of element group n. |

The list starts at group 0 and ends at the highest group that has a non-empty
element.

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
control_timestep 0 1 1
target_item 0 -post_group_volume_summed 0 0
target_value 0 1. 1.e-9
end_data
```

The database line `post_group_volume_summed 1` gives the volume of the single
unit square element in group 0, which the target checks.

## Notes

- The record has no index: `target_item` and `control_print` address it at
  index 0, and the member number is the group number.
- The record is created only when it is requested; otherwise it is absent
  from the database file.
- Elements with `element_empty -yes` are left out; the value `-front` counts
  as non-empty. An element without an `element_group` record counts in group
  0.
- The values are the summed `element_volume` record of the group's elements.
- On the three-element test model
  `validation-suite/test-2026/post_count_data1.dat` the record holds `2 1`
  for the two groups, as the Professional gives.

## Differences with the Professional version

- The Professional fills the record in every run. Here it is computed only
  when a `target_item` or a `control_print` asks for it, so other database
  files do not change. The values are the same. Row
  `POST-GROUP-VOLUME-ON-DEMAND` of
  [DIVERGENCES-PROFESSIONAL.md](../DIVERGENCES-PROFESSIONAL.md).

## See also

- [post_global_summed](post_global_summed.md)
- [post_force_edge_summed](post_force_edge_summed.md)
- [post_apply](post_apply.md)
