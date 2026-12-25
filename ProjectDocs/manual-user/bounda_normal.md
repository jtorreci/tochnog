# bounda_normal

Lets the selected nodes slide on a plane by removing the velocity component normal to the plane.

**Status:** complete

## Description

`bounda_normal` gives the normal vector of a plane on which the selected nodes can slide: the velocity component normal to the plane is set to zero and the components in the plane are left free. It is the plane of a frictionless wall or of a symmetry plane.

The record belongs to a boundary index. It acts on the velocity dofs set by that boundary's `bounda_unknown` record, and it also supplies the normal direction for the `-veln` token of that record (see [bounda_dof](bounda_dof.md)).

## Syntax

```
bounda_normal <index> <normal_x> <normal_y> <normal_z>
bounda_unknown <index> <node selection> -velx -vely [-velz]
```

All three components must be written in every dimension; components beyond the number of space dimensions are ignored. The vector need not be of unit length.

## Parameters

| Parameter | Meaning |
|---|---|
| `index` | Boundary index; it is the index of the `bounda_unknown` record whose velocity is projected. |
| `normal_x`, `normal_y`, `normal_z` | Components of the normal vector of the plane. A zero vector switches the record off. |

## Example

A 2 x 2 mesh of `-quad4` elements with the bottom edge held and the top edge given `-velx` = `-vely` = 1. `bounda_normal 1 1. 0. 0.` describes the plane x = const, so the velocity normal to it is removed: the top nodes keep the velocity `(0, 1)`.

```tochnog
echo -no
number_of_space_dimensions 2
materi_velocity
materi_displacement
materi_stress
end_initia
node 1 0 0
node 2 1 0
node 3 2 0
node 4 0 1
node 5 1 1
node 6 2 1
node 7 0 2
node 8 1 2
node 9 2 2
element 1 -quad4 1 2 4 5
element 2 -quad4 2 3 5 6
element 3 -quad4 4 5 7 8
element 4 -quad4 5 6 8 9
group_type 0 -materi
group_materi_elasti_young 0 100.
group_materi_elasti_poisson 0 0.
group_materi_memory 0 -total_linear
bounda_unknown 0 -ra -from 1 -to 3 -ra -velx -vely
bounda_time 0 0. 0. 10. 0.
bounda_unknown 1 -ra -from 4 -to 6 -ra -velx -vely
bounda_time 1 0. 1. 10. 1.
bounda_normal 1 1. 0. 0.
control_timestep 0 1. 1.
target_item 0 -node_dof 5 -vely
target_value 0 1. 1.e-8
target_item 1 -node_dof 5 -velx
target_value 1 0. 1.e-8
end_data
```

Look at `node_dof  5  0 1 0 1 ...` in the `.dbs` file: the velocity of node 5 is `(0, 1)`, in the plane x = const.

## Notes

- The projection is the orthogonal one: with `v` the velocity of the node and `n` the normal, the new velocity is `v - (v.n/|n|^2) n`. It is applied to the velocity dofs of the node, so the result does not depend on the length of the normal vector.
- Only the velocity dofs are projected; strains, stresses and other dofs are untouched. `materi_velocity` must be initialized.
- The projection is applied to the whole velocity vector of the node each time a dof of the record has been set. With one velocity dof named in the record, the result is the projection of that component together with the current values of the other components; with several velocity dofs named, the last one is the one the load sets before the final projection. Check the node dof in the `.dbs` when the record names more than one velocity component.
- The record requires a `bounda_unknown` record at the same index (`data_required` in `db_records.cc`). With only a `bounda_dof` record the run stops with `Data item : bounda_normal` / `can only be used in combination with : bounda_unknown`, unless `check_combination -no` is set.
- A `bounda_normal` of a boundary whose record selects its nodes through a geometry is not used for the `-veln` token, because `-veln` takes the normal of the geometry entity there; it is still used for the velocity projection of the dofs named in the record.
- The same condition on a geometry-selected boundary can be written without a `bounda_normal` by giving `-veln` to the record; the constraint is then generated as a multi point constraint (see [bounda_dof](bounda_dof.md)).

## Differences with the Professional version

- In 2D the Professional manual asks for `normal_x` and `normal_y` only; here the record needs all three values in every dimension, and the unused `normal_z` is ignored. No row in the divergence table.

## See also

- [bounda_dof](bounda_dof.md)
- [mpc_node_number](mpc_node_number.md)
