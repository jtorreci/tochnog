# node_lhside

The nodal left-hand side (diagonal) value of the last element loop of a step, per node and per principal dof.

**Status:** complete

## Description

`node_lhside` is the diagonal of the system matrix that the element loop assembles for a node, printed in the database per node and per principal dof next to [node_rhside](node_rhside.md). What the value means depends on the dof:

- **Solved dofs** (velocity, displacement, temperature and the other unknowns): the diagonal contribution of the element loop. For an ordinary continuum model it is 0, with the iterative and the direct solver alike. Node springs and dampers (`node_stiffness`, `node_damping`) and contact penalties add their terms to it.
- **Recovered material dofs** (stress, total, elastic and plastic strain, the per-model plastic strains, `materi_plasti_kappa`, `materi_plasti_f` and `materi_work`): the denominator of the nodal recovery, which is the number of adjacent elements, independent of the size of those elements. For these dofs `node_rhside` is `node_lhside` times `node_dof`, so the pair gives both the recovered value and the number of elements that meet at the node.

The record is printed by `control_print_database -yes`. The program resets it at the start of every iteration in `iteration_start()` (`top.cc`), so an input value of `node_lhside` has no effect; the input reader accepts the name.

## Syntax

```
node_lhside  node  value_0 value_1 ...
```

## Parameters

| Parameter | Meaning |
|---|---|
| `node` | Node number. |
| `value_n` | One real value per principal dof, in the order of `dof_label`. Solved dofs: the assembled diagonal. Recovered material dofs: the recovery denominator, the count of adjacent elements. |

The record holds one real value per principal dof (`data_length` `ini.npuknwn` in `db_records.cc`), in the same order as `node_dof`. The stress count is assembled in the element loop, where the recovery weights of every adjacent element are added to the node. At the end of the step `node_rhside_recovered_absolute()` in `post.cc` reads that stress slot and copies it into the other recovered positions, where it forms the matching `node_rhside` numerator.

## Example

Two `-quad4` elements of widths 1 and 3 sharing node 2. The bottom edge is fixed and the top edge moves down by 0.01, so the model deforms and the recovered fields are filled.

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
control_timestep 0 1. 1.
end_data
```

In the database, the velocity positions of every node read 0, node 5 (in both elements) reads 2 in every recovered position, and the other nodes read 1.

## Output

`node_lhside <node> <value per principal dof>` in the database, written by `control_print_database -yes`. `target_item` and `post_node` read it like any nodal record, for example `target_item 0 -node_lhside 5 -eptxx`.

## Notes

- The velocity positions of a plain continuum model have no diagonal term in the element loop, which is why they read 0; with `node_stiffness`, `node_damping` or a contact penalty the added terms are printed.
- The recovered denominator requires the stress slot of the dof list, that is, `materi_stress` in the initialization part. Without it the strain components keep the internal incremental weights of the update.
- The records are reset with `db_set_dbl` in `iteration_start()` (`top.cc`) and filled in the element loop; `node_rhside_recovered_absolute()` in `post.cc` sets the recovered positions to the denominator of the stress slot.
- The count does not depend on the volume of the elements: a thin and a wide element count the same.

## Differences with the Professional version

None known.

## See also

- [node_rhside](node_rhside.md)
- [node_bounded_index](node_bounded_index.md)
- [post_node](post_node.md)

## History

The recovered denominator of the stress and kappa slots already existed; the printed record for every recovered slot was aligned with the Professional binary of 02-08-2026 on 2026-12-12 (the record is printed since then, with the element count in the strain, plastic strain, f and work positions).
