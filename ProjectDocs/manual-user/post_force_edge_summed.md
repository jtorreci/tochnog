# post_force_edge_summed

Total force of the `force_edge` records, integrated over the edges, one value per space direction.

**Status:** complete

## Description

`post_force_edge_summed` is an output record with the total force that the
`force_edge` records apply, one value per space direction. It uses the same
edge quadrature and the same factors as the load assembly in `area()`
(`area.cc`), so the values are exactly the total load that the records
distribute over the nodes.

`post_force_edge_summed_calculate()` in `post.cc` computes the record at
every step close, before the control prints. It runs only when
`post_item_requested()` in `post.cc` reports that a `target_item` or a
`control_print` names the record; otherwise the record is not created. Time
dependent loads are therefore reflected at each step.

## Syntax

```
target_item <index> -post_force_edge_summed 0 <component>
control_print <index> -post_force_edge_summed
```

## Parameters

| Parameter | Meaning |
| --- | --- |
| `<index>` | Index of the `target_item` or `control_print` record. |
| `<component>` | 0 for x, 1 for y, 2 for z; one value per space dimension. |

## Example

The base model with a vertical edge load of 2 along the top edge (nodes 3 and
4, length 1):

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
geometry_line 1 0 1 1 1 1.e-4
force_edge 0 0. 2.
force_edge_geometry 0 -geometry_line 1
control_timestep 0 1 1
target_item 0 -post_force_edge_summed 0 0
target_value 0 0. 1.e-9
target_item 1 -post_force_edge_summed 0 1
target_value 1 2. 1.e-9
end_data
```

The database line `post_force_edge_summed 0 2` holds the total force: 0 in x
and 2 in y, which the two targets check.

## Output

The record holds `number_of_space_dimensions` values, the total force in each
space direction. It has no index. It exists only when a `target_item` or a
`control_print` asks for it.

## Notes

- All active `force_edge` (`force_element_edge`) indices are summed, with
  their geometry or node list, their element, group, side and node
  restrictions, the time factor of `force_edge_sine`, `force_edge_time` or
  `force_edge_time_file` (default 1), the spatial factor `force_edge_factor`
  and the per-node factor of `force_edge_node_factor`.
- Only the sides of the continuum element types that carry edge loads are
  summed: `tria3`, `tria6`, `quad4`, `quad9`, `quad6`, `quad16`, `tet4`,
  `hex8` and `hex27`. Other elements are skipped.
- `force_edge_normal` and `force_edge_projected` are not part of this sum;
  they have their own records.
- On `validation-suite/test-2026/quad6_post_force_edge_summed1.dat` a
  `quad6` with a load of 1 in y on the 3-node top side of length 2 and a load
  of 1 in x on the left side of length 1 gives `1 2`, as the Professional
  gives.

## Differences with the Professional version

- The Professional fills this record in every run. Here it is computed only
  when a `target_item` or `control_print` asks for it, so other database
  files do not change. The values are the same. Row
  `POST-GROUP-VOLUME-ON-DEMAND` of
  [DIVERGENCES-PROFESSIONAL.md](../DIVERGENCES-PROFESSIONAL.md).

## See also

- [post_group_volume_summed](post_group_volume_summed.md)
- [post_global_summed](post_global_summed.md)
- [post_apply](post_apply.md)
- [check_target](check_target.md)
