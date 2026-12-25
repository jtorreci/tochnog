# bounda_factor_parabolic_x

Multiplies the load of a boundary by a quadratic polynomial in the x coordinate of the node.

**Status:** complete

## Description

A `bounda_time` table applies the same load to every node of a boundary. `bounda_factor_parabolic_x` multiplies that load at each node by a factor that is quadratic in `x`:

```
factor = a0 + a1*x + a2*x^2
```

so one record gives a parabolic boundary value along `x`, for example a prescribed velocity or pressure with a peak in the middle of an edge.

## Syntax

```
bounda_factor_parabolic_x <index> <a0> <a1> <a2>
```

## Parameters

| Parameter | Meaning |
|---|---|
| `index` | Boundary index of the record whose load is multiplied. |
| `a0` | Constant term of the factor. |
| `a1` | Coefficient of `x`. |
| `a2` | Coefficient of `x^2`. |

## Example

Two `-quad4` elements in a row, with the bottom edge held and the top edge (nodes 4, 5 and 6 at x = 0, 1 and 2) given a prescribed `-vely` with a load of 1. `bounda_factor_parabolic_x 1 1. 0. 2.` multiplies it by `1 + 2x^2`, which is 1, 3 and 9 at the three nodes.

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
bounda_factor_parabolic_x 1 1. 0. 2.
control_timestep 0 1. 1.
target_item 0 -node_dof 5 -vely
target_value 0 3. 1.e-8
target_item 1 -node_dof 6 -vely
target_value 1 9. 1.e-8
end_data
```

Look at `node_dof  5  0 3 0 3 ...` and `node_dof  6  0 9 0 9 ...` in the `.dbs` file: the vertical velocity follows `1 + 2x^2`.

## Notes

- `BOUNDA_FACTOR_PARABOLIC_X` is defined as a variable-length double precision record in `db_records.cc`. `bounda()` in `bounda.cc` reads its three coefficients and applies the parabolic factor after the linear `bounda_factor` calculation.
- When all three coefficients are zero the record has no effect: the load is multiplied by 1, not by 0.
- Only `x` is available; there is no parabolic factor in `y` or `z`.
- When both [bounda_factor](bounda_factor.md) and `bounda_factor_parabolic_x` are present for the same boundary index and this record is not all zero, this factor is the one that is used.
- The factor multiplies the value prescribed through `bounda_unknown` or `bounda_dof`, and a prescribed acceleration. It does not act on [bounda_water](bounda_water.md), on the `-topres` conversion of [bounda_dof](bounda_dof.md), on a rotation boundary or on a force record.
- The coordinates are those of the `node` record, that is the current mesh coordinates.

## Differences with the Professional version

No known differences.

## See also

- [bounda_factor](bounda_factor.md)
- [bounda_dof](bounda_dof.md)
