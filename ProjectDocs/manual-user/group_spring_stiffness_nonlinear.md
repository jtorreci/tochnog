# group_spring_stiffness_nonlinear

Gives the spring stiffness as a piecewise linear function of the spring elongation.

**Status:** complete

## Description

The record holds pairs of elongation and stiffness for the springs of an element group. For each increment, the stiffness is read from the diagram at the midpoint of the total elongation of the increment. For a piecewise linear diagram this gives the integral of the spring force along a linear strain path. Outside the given elongation range the nearest end stiffness is used.

When the record is present, it overrides `group_spring_stiffness` for that group. The total elongation is written to `element_spring_strain`.

The record is defined in `db_records.cc` (`GROUP_SPRING_STIFFNESS_NONLINEAR`) with item type `DOUBLE_PRECISION`, a variable length (`DATA_ITEM_SIZE`, fixed length 0), data class `SPRING`, required record `GROUP_TYPE`, and one table per element group. It is read in `spring.cc` by `spring()`. With `linear_calculation_apply -yes`, `general.cc` (`linear_calculation_apply_transform()`) replaces it by `group_spring_stiffness` at elongation zero and removes the table.

## Syntax

```
group_spring_stiffness_nonlinear <index> <eps_0> <k_0> <eps_1> <k_1> ...
```

`index` is the element group. The values are pairs: `eps_i` is a total spring elongation and `k_i` is the stiffness at that elongation. The sequence must contain at least two pairs and an even number of values; a shorter or odd record is an input error. The elongation values should increase; a gap between two equal elongations is not rejected at input time.

## Parameters

| Parameter | Meaning |
|---|---|
| `index` | Element group number. |
| `eps_i` | DOUBLE, total spring elongation (length, not divided by the initial length) at table point `i`. |
| `k_i` | DOUBLE, spring stiffness (force per length) at table point `i`. |
| `eps_0 ... k_n` | Variable length, at least 4 values and an even count. No default; when the record is absent `group_spring_stiffness` is used. |

## Example

A `-spring2` element with stiffness 0 at elongation 0 and 1 at elongation 1. The node moves 0.5, so the midpoint elongation is 0.25 and the stiffness is 0.25.

```tochnog
(
A spring2 element with a nonlinear stiffness diagram.
)
echo -no
number_of_space_dimensions 2
materi_velocity
materi_displacement
end_initia
node 1 0. 0.
node 2 1. 0.
element 1 -spring2 1 2
group_type 0 -spring
group_spring_memory 0 -total_linear
group_spring_direction 0 1.0 0.0
group_spring_stiffness_nonlinear 0 0. 0. 1. 1.
bounda_dof 1 1 -velx -vely
bounda_time 1 0.
bounda_dof 2 2 -velx
bounda_time 2 0.5
bounda_dof 3 2 -vely
bounda_time 3 0.
control_timestep 10 1.0 1.
end_data
```

## Notes

The length check and the interpolation are in `spring.cc` (`spring()`). If both `group_spring_stiffness_nonlinear` and `group_spring_stiffness` are present, the nonlinear diagram supplies the stiffness for every increment.

With `linear_calculation_apply -yes`, the table is reduced to the stiffness at elongation zero by linear interpolation, or to the nearest end value when zero is outside the table.

## Differences with the Professional version

No known differences.

## See also

- [group_spring_direction](group_spring_direction.md)
- [group_spring_memory](group_spring_memory.md)
- [element_spring_strain](element_spring_strain.md)
- [linear_calculation_apply](linear_calculation_apply.md)
