# post_node

Sums, averages or takes the moment of a nodal data item over a set of nodes.

**Status:** complete

## Description

`post_node` reads a nodal data item value at a set of nodes and combines
those values. With `-node_rhside -sum` it gives, for example, the total
reaction force on a boundary. `post()` in `post.cc` collects the nodes with
`parallel_post_node()`, applies the operation, multiplies by
[post_node_factor](post_node_factor.md) and writes `post_node_result` at the
same index.

## Syntax

```
post_node <index> <data_item> <operat> -all
post_node <index> <data_item> <operat> <node_number>
post_node <index> <data_item> <operat> -ra <node> ... -ra
post_node <index> <data_item> <operat> -ra -from <first> -to <last> -ra
post_node <index> <data_item> <operat> <geometry_item> <geometry_index>
```

## Parameters

| Parameter | Meaning |
| --- | --- |
| `index` | Index of the `post_node`, `post_node_factor` and `post_node_result` records. |
| `data_item` | A DOUBLE PRECISION nodal data item such as `-node_rhside` or `-node_dof`. An INTEGER item is an input error. |
| `operat` | `-sum`, `-average` or `-moment`. |
| nodes | `-all`, one node number, a node range `-ra ... -ra`, or a geometry entity with its index. |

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
post_node 1 -node_dof -average -all
control_timestep 0 1 1
target_item 0 -post_node_result 0 1
target_value 0 2. 1.e-9
target_item 1 -post_node_result 1 1
target_value 1 0.5 1.e-9
end_data
```

The y components of `node_dof` at the four nodes add up to 2 and average to
0.5; member 1 of `post_node_result 0` and `post_node_result 1` holds those
values.

## Output

`post_node_result` at the same index, one value per value of the data item.
For `-node_rhside -moment` the record holds three values, the moment
components around the origin. Nothing is written when no node matches.

## Notes

- Only nodes where the data item is active are counted, and that count is the
  divisor of `-average`; `-sum` and `-moment` are not divided.
- `-moment` is implemented only with `-node_rhside`. It needs `materi_velocity`;
  without it the run stops with
  `Error: post_node -node_rhside -moment needs materi_velocity.` With another
  data item `-moment` behaves like `-sum`.
- The moment is taken around the origin: M = sum r x F over the selected
  nodes, where F is the velocity part of `node_rhside` and r the node
  coordinates. In 2D the z component is `x Fy - y Fx`.
- A node range is expanded by `range_expand()` in `range.cc`: `-ra ... -ra`
  lists node numbers and intervals `-ra -from <first> -to <last> -ra` (with
  an optional `-step <n>`) are expanded, and both may be mixed in one range.

## Differences with the Professional version

- `-node_rhside -moment`: this program gives the moment around the origin for
  any node set, as the manual states. The Professional accepts `-moment` only
  with `-geometry_circle` or `-geometry_point` and gives another value. Row
  `C220-POST-NODE-MOMENT` of
  [DIVERGENCES-PROFESSIONAL.md](../DIVERGENCES-PROFESSIONAL.md). For the
  moment around another point P, take the resultant R of the same nodes with
  `-node_rhside -sum` and use M_P = M_O - (x_P R_y - y_P R_x); in 3D
  M_P = M_O - r_P x R.
- An INTEGER data item stops the input with `Error: a DOUBLE PRECISION data
  item is required here, not the INTEGER item: <name>` and
  `Error detected for data item : post_node`. The Professional returns 0 for
  `post_node` without a message. Row `C54-TYPE` of
  [DIVERGENCES-PROFESSIONAL.md](../DIVERGENCES-PROFESSIONAL.md).

## See also

- [post_node_factor](post_node_factor.md)
- [node_rhside](node_rhside.md)
- [node_force](node_force.md)
- [check_target](check_target.md)
- [post_apply](post_apply.md)

## History

The node range form `-ra ... -ra` was added on 2026-12-08; before, the record
stopped with `Length too small of : post_node` (test `post_node_range1.dat`:
on a 1D bar the summed `node_rhside` of node 2 is -30 and the average over
nodes 1 and 2 is 0). Since 2026-12-11 the sum of `-node_rhside` on a model
with `materi_strain_total` matches the Professional.
