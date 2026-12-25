# force_element_edge_multi_linear_factor_x

Multiplies the load of `force_edge` by a piecewise-linear factor of the x coordinate.

**Status:** complete

## Description

`force_element_edge_multi_linear_factor_x` gives a multiplication factor as a multilinear function of x that is applied to the `force_edge` record of the same index. It is used for a distributed edge load that acts only on a part of an edge, or that varies along the edge: a surcharge over half a foundation, a load that tapers to zero at one end.

The record is read in `force_factor()` in `force.cc`; its definition is `FORCE_ELEMENT_EDGE_MULTI_LINEAR_FACTOR_X` in `db_records.cc` (a double record of variable length that requires a `force_edge` record of the same index).

## Syntax

```
force_edge_multi_linear_factor_x <index> <x_0> <factor_0> <x_1> <factor_1> ...
```

The record holds pairs of an x coordinate and a multiplication factor. Give the x values in ascending order. It belongs to the `force_element_edge` record (`force_edge` in the Professional spelling) of the same index, which needs its `_geometry` record to select the loaded sides.

```
force_element_edge 4 0.0 -5.00
force_element_edge_geometry 4 -geometry_line 3
force_element_edge_multi_linear_factor_x 4 0.0 1.0 50.0 1.0 50.0001 0.0 100.0 0.0
```

## Parameters

| Parameter | Meaning |
|---|---|
| `index` | Index of the `force_edge` record to which the factor applies. |
| `x_i` | An x coordinate of the diagram. |
| `factor_i` | Multiplication factor at `x_i`. |

Between two consecutive pairs the factor is interpolated linearly. To the left of the first x the factor is 0, and to the right of the last x it remains the last factor. Give a last factor of 0 to switch the load off beyond the last x.

## Example

Two separate `-quad4` columns of width 0.5, both fixed at the bottom, with a downward edge load of 1 on the line `y = 1` over both. The diagram is 1 from `x = 0` to `x = 0.5` and 0 beyond, so only the left column is loaded. With `E = 1` and `nu = 0` the left column settles uniformly to -1 and the right column does not move.

```tochnog
echo -no
number_of_space_dimensions 2
materi_velocity
materi_displacement
materi_stress
end_initia
node 1 0 0
node 2 0.5 0
node 3 0 1
node 4 0.5 1
node 5 1 0
node 6 1.5 0
node 7 1 1
node 8 1.5 1
element 1 -quad4 1 2 3 4
element 2 -quad4 5 6 7 8
group_type 0 -materi
group_materi_elasti_young 0 1.
group_materi_elasti_poisson 0 0.
group_materi_memory 0 -total_linear
bounda_dof 0 -ra 1 2 5 6 -ra -velx -vely
geometry_line 1 0 1 1.5 1 1.e-6
force_edge 0 0. -1.
force_edge_geometry 0 -geometry_line 1
force_edge_multi_linear_factor_x 0 0. 1. 0.5 1. 0.5001 0. 1.5 0.
control_timestep 0 1. 1.
target_item 1 -node_dof 3 -disy
target_value 1 -1. 1.e-8
target_item 2 -node_dof 7 -disy
target_value 2 0. 1.e-8
end_data
```

Look at `disy` in the `node_dof` lines of the `.dbs` file: the top nodes 3 and 4 of the left column settle to -1 and the top nodes 7 and 8 of the right column stay at 0.

```
node_dof  3  0 -1 0 -1 0 0 0 -1 0 0
node_dof  7  0 0 0 0 0 0 0 0 0 0
```

## Notes

- The factor is evaluated per edge node from the x coordinate of that node, and multiplies the nodal share of the load: the force at node k is `value * share_k * factor(x_k)`, times the other factors of the load (the time factor, `force_edge_node_factor` and `force_edge_factor`). On a linear side the nodal shares are equal, so a factor that varies linearly along the side is integrated exactly by the lumped shares.
- The x coordinate is the reference coordinate of the node (`node_start_refined`) when that record exists, otherwise the current coordinate. The factor describes how the load is distributed over the material, so it travels with the material when the mesh moves.
- The record only multiplies the load of `force_edge`. It has no effect on `force_edge_normal`, `force_edge_water` or `force_edge_projected`.
- The multilinear factor is applied inside `force_factor()`, in the same place as `force_edge_factor`: when both records are present, the two factors are multiplied.
- Because the value to the right of the last pair is the last factor, a diagram that ends with a nonzero factor keeps the load at that level for all larger x; a diagram that ends with 0 switches the load off there.
- The record can only be used together with a `force_edge` record of the same index (`check_combination`).

## Differences with the Professional version

No known differences.

## See also

- [force_edge_diagram](force_edge_diagram.md)
- [force_edge_volume_aliases](force_edge_volume_aliases.md)
- [force_edge_projected](force_edge_projected.md)
