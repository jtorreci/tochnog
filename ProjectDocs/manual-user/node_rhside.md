# node_rhside

The nodal right-hand side of the last element loop of a step, per node and per principal dof.

**Status:** complete

## Description

`node_rhside` is the right-hand side that the element loop assembles for a node, printed in the database per node and per principal dof. Its meaning depends on the dof:

- **Solved dofs** (velocity, displacement, temperature and the other unknowns): the residual of the equations. At a prescribed node it is the reaction force, and summing it over a boundary with `post_node ... -node_rhside -sum` gives the total force on that boundary.
- **Recovered material dofs** (stress, total, elastic and plastic strain, the per-model plastic strains, `materi_plasti_kappa`, `materi_plasti_f` and `materi_work`): the numerator of the nodal recovery, the sum over the adjacent elements of their nodal values. With the usual element rules this is the nodal value times the number of adjacent elements, so a node shared by four `-quad4` elements reports four times its strain. The count of adjacent elements is printed as [node_lhside](node_lhside.md), and `node_rhside` is `node_lhside` times `node_dof`.

The record is printed by `control_print_database -yes` and is read by `post_node` and by `target_item`. The program resets it at the start of every iteration in `iteration_start()` (`top.cc`), so an input value of `node_rhside` has no effect.

## Syntax

```
node_rhside  node  value_0 value_1 ...
```

## Parameters

| Parameter | Meaning |
|---|---|
| `node` | Node number. |
| `value_n` | One real value per principal dof, in the order of `dof_label`. Solved dofs: the assembled residual. Recovered material dofs: the recovery numerator. |

The record holds one real value per principal dof (`data_length` `ini.npuknwn` in `db_records.cc`), in the same order as `node_dof`. At the end of the step `node_rhside_recovered_absolute()` in `post.cc` sets each recovered position to `node_dof` times the recovery denominator of the stress slot.

## Example

Two `-quad4` elements of widths 1 and 3 sharing node 2. The bottom edge is fixed, the top edge moves down by 0.01, and the top nodes are summed into `post_node_result`.

```tochnog
echo -no
number_of_space_dimensions 2
materi_velocity
materi_strain_total
materi_stress
end_initia
node 1 0. 0.
node 2 1. 0.
node 3 4. 0.
node 4 0. 2.
node 5 1. 2.
node 6 4. 2.
element 1 -quad4 1 2 4 5
element 2 -quad4 2 3 5 6
group_type 0 -materi
group_materi_elasti_young 0 1000.
group_materi_elasti_poisson 0 0.25
bounda_dof 0 -ra 1 2 3 -ra -vely
bounda_time 0 0. 0. 1. 0.
bounda_dof 1 -ra 4 5 6 -ra -vely
bounda_time 1 0. 0. 1. -0.01
post_node 0 -node_rhside -sum -ra 4 5 6 -ra
control_timestep 0 1. 1.
end_data
```

In the database, node 5 reports a recovered strain numerator of twice its nodal value: `eptyy` is -0.01 where `node_dof` is -0.005 and `node_lhside` is 2. `post_node_result 0` holds the summed reaction of the top edge, 21.3333 in the y position.

## Output

`node_rhside <node> <value per principal dof>` in the database, written by `control_print_database -yes`; the record is read by `target_item`, for example `target_item 0 -node_rhside 5 -eptyy`, and by `post_node` with `-sum`, `-average` or `-moment`.

## Notes

- The recovered numerator needs the stress slot of the dof list, that is, `materi_stress` in the initialization part. Without it the strain components keep the residual of the incremental update.
- `node_rhside` is also read as `-node_rhside` in the value name of a `target_item`; its dof names are those of `dof_label`.
- The element force and the moment of a boundary follow from the same record with [post_node](post_node.md), for example `post_node 0 -node_rhside -sum -geometry_line 1`.
- `node_rhside_previous` keeps a copy of the assembled right-hand side of the previous step for `bounda_time_until_force` and for [post_node_rhside_ratio](post_node_rhside_ratio_method.md).

## Differences with the Professional version

None known.

## See also

- [node_lhside](node_lhside.md)
- [post_node](post_node.md)
- [node_dof_family](node_dof_family.md)

## History

The recovered positions of the record were aligned with the Professional binary of 02-08-2026 on 2026-12-11, after which the strain, plastic strain, f and work positions hold the absolute numerator instead of the residual of the incremental update; the matching denominator is printed as `node_lhside` since 2026-12-12.
