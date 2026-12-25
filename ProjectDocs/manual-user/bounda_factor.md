# bounda_factor

Multiplies the load of a boundary by a linear polynomial in the node coordinates.

**Status:** complete

## Description

A `bounda_time` table applies the same load to every node of a boundary. `bounda_factor` multiplies that load at each node by a factor that varies linearly with the position of the node, so one record gives a linearly varying boundary value: a pressure that grows along an edge, a prescribed velocity proportional to a coordinate, and so on.

The factor uses the current node coordinates:

- 1D: `a0 + a1*x`
- 2D: `a0 + a1*x + a2*y`
- 3D: `a0 + a1*x + a2*y + a3*z`

Coefficients of the dimensions that are not active are ignored.

## Syntax

```
bounda_factor <index> <a0> <a1>
bounda_factor <index> <a0> <a1> <a2>
bounda_factor <index> <a0> <a1> <a2> <a3>
```

Give two coefficients in 1D, three in 2D and four in 3D. Coefficients that are left out are taken as zero.

## Parameters

| Parameter | Meaning |
|---|---|
| `index` | Boundary index of the record whose load is multiplied. |
| `a0` | Constant term of the factor. |
| `a1` | Coefficient of `x`. |
| `a2` | Coefficient of `y` (2D and 3D). |
| `a3` | Coefficient of `z` (3D). |

## Example

Two `-quad4` elements in a row, with the bottom edge held and the top edge (nodes 4, 5 and 6 at x = 0, 1 and 2) given a prescribed `-vely` with a load of 1. `bounda_factor 1 1. 2.` multiplies it by `1 + 2x`, which is 1, 3 and 5 at the three nodes.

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
group_type 0 -materi
group_materi_elasti_young 0 100.
group_materi_elasti_poisson 0 0.
group_materi_memory 0 -total_linear
bounda_dof 0 -ra -from 1 -to 3 -ra -velx -vely
bounda_time 0 0. 0. 10. 0.
bounda_dof 1 -ra 4 5 6 -ra -vely
bounda_time 1 0. 1. 10. 1.
bounda_dof 2 -ra 4 5 6 -ra -velx
bounda_time 2 0. 0. 10. 0.
bounda_factor 1 1. 2.
control_timestep 0 1. 1.
target_item 0 -node_dof 5 -vely
target_value 0 3. 1.e-8
target_item 1 -node_dof 6 -vely
target_value 1 5. 1.e-8
end_data
```

Look at `node_dof  5  0 3 0 3 ...` and `node_dof  6  0 5 0 5 ...` in the `.dbs` file: the vertical velocity follows `1 + 2x`.

## Notes

- `BOUNDA_FACTOR` is defined as a variable-length double precision record in `db_records.cc`. `bounda()` in `bounda.cc` pads the coefficients to four values and applies the factor to the prescribed load at each selected node.
- When every coefficient is zero the record has no effect: the load is multiplied by 1, not by 0.
- The factor multiplies the value prescribed through `bounda_unknown` or `bounda_dof`, and a prescribed acceleration. It does not act on [bounda_water](bounda_water.md), on the `-topres` conversion of [bounda_dof](bounda_dof.md), on a rotation boundary or on a force record.
- When both `bounda_factor` and [bounda_factor_parabolic_x](bounda_factor_parabolic_x.md) are present for the same boundary index and neither is all zero, the parabolic factor is the one that is used.
- The coordinates are those of the `node` record, that is the current mesh coordinates.

## Differences with the Professional version

No known differences.

## See also

- [bounda_factor_parabolic_x](bounda_factor_parabolic_x.md)
- [bounda_dof](bounda_dof.md)
- [geometry_factor](geometry_factor.md)
