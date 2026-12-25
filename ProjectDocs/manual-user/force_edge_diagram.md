# force_edge_diagram

Multiplies the edge load of `force_edge` by a factor that depends on the vertical displacement of the edge node.

**Status:** complete

## Description

`force_edge_diagram` gives, for the `force_edge` record with the same index, a diagram of multiplication factors as a function of the vertical displacement. The factor is evaluated per edge node and multiplies that node's share of the edge load. It is used when the load has to follow the settlement of the structure, for example a load that decreases as a footing settles.

The record is read in `area()` in `area.cc`; its definition is `FORCE_ELEMENT_EDGE_DIAGRAM` in `db_records.cc`.

## Syntax

```
force_edge_diagram <index> <u_0> <factor_0> <u_1> <factor_1> ...
```

The diagram holds pairs of a vertical displacement `u` and a multiplication factor, at least two pairs, an even number of values. The record belongs to the `force_edge` record of the same index, and that record needs its `force_edge_geometry` record, which selects the loaded sides. The diagram only multiplies the load of `force_edge`; it has no effect on `force_edge_normal`, `force_edge_water` or `force_edge_projected`.

```
force_edge 0 0. -1.
force_edge_geometry 0 -geometry_line 1
force_edge_diagram 0 -1. 0. 0. 1.
```

In geotechnical models the vertical displacements are usually negative. Give the displacements in ascending order.

## Parameters

| Parameter | Meaning |
|---|---|
| `index` | Index of the `force_edge` record to which the diagram applies. |
| `u_i` | A vertical displacement, in ascending order. |
| `factor_i` | Multiplication factor at `u_i`. Between two points the factor is interpolated linearly; outside the diagram it is 0. |

## Example

Two `-quad4` columns side by side, `E = 10` on the left and `E = 100` on the right, `nu = 0`, both fixed at the bottom, with a downward edge load of 1 on the top line of both columns. The diagram `-1 0 0 1` gives a factor of 1 at zero displacement and 0 at a settlement of -1, so the factor is `1 + disy` at each top node.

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
element 1 -quad4 1 2 4 5
element 2 -quad4 2 3 5 6
element_group 1 0
element_group 2 1
group_type 0 -materi
group_materi_elasti_young 0 10
group_materi_elasti_poisson 0 0
group_materi_memory 0 -total_linear
group_type 1 -materi
group_materi_elasti_young 1 100
group_materi_elasti_poisson 1 0
group_materi_memory 1 -total_linear
bounda_dof 0 1 -velx -vely
bounda_dof 1 2 -velx -vely
bounda_dof 2 3 -velx -vely
bounda_dof 3 4 -velx
bounda_dof 4 5 -velx
bounda_dof 5 6 -velx
force_edge 0 0 -1
geometry_line 1 0 1 2 1 1.e-3
force_edge_geometry 0 -geometry_line 1
force_edge_diagram 0 -1. 0. 0. 1.
control_timestep 0 1 1
target_item    1  -node_dof 4 -disy
target_value   1  -8.999999999998e-02 1.e-10
target_item    2  -node_dof 5 -disy
target_value   2  -1.785123966942e-02 1.e-10
target_item    3  -node_dof 6 -disy
target_value   3  -9.900000000003e-03 1.e-10
end_data
```

Look at `disy` of the top nodes in the `node_dof` lines of the `.dbs` file. The three values follow the factor of each node: nodes 4, 5 and 6 settle to -0.09, -0.01785 and -0.0099, so their factors are 0.91, 0.98215 and 0.9901.

```
node_dof  4  0 -0.09 0 -0.09 0 0.360743801653 0 -0.9 0 0
node_dof  5  0 -0.0178512396694 0 -0.0178512396694 0 0.379152892562 0 -0.981818181818 0 0
node_dof  6  0 -0.0099 0 -0.0099 0 0.397561983471 0 -0.99 0 0
```

## Notes

### The factor and the displacement used

- The vertical displacement is the last space component: `disx` in 1D, `disy` in 2D and `disz` in 3D.
- The element loop reads the nodal displacements before the solve, so the factor follows the settlement one equilibrium iteration behind: the first iteration of a step uses the displacement at the start of the step.
- `table_xy()` in `math.cc` evaluates the diagram: the factor is interpolated linearly between two consecutive points and is 0 when the displacement lies outside the diagram. Give the displacements in ascending order; a pair whose displacement is not larger than the previous one stops the run with an error on `FORCE_EDGE_DIAGRAM`.
- The record needs `materi_displacement`. Without it the run stops with `Error: force_edge_diagram needs materi_displacement (the factor is taken from the vertical displacement)`.
- At least two pairs are required; a shorter or odd record stops with `Error: force_edge_diagram needs pairs of vertical displacement and factor, at least two pairs.`
- The factor multiplies the other factors of the load: the time factor of `force_edge_time`, `force_edge_sine` or `force_edge_time_file`, the spatial factors of `force_edge_factor` and `force_edge_multi_linear_factor_x`, and `force_edge_node_factor`.

## Differences with the Professional version

No known differences.

## See also

- [force_element_edge_multi_linear_factor_x](force_element_edge_multi_linear_factor_x.md)
- [force_edge_volume_aliases](force_edge_volume_aliases.md)
- [force_gravity_geometry](force_gravity_geometry.md)
