# post_calcul_absolute

Replaces every value that `post_calcul` calculates by its absolute value.

**Status:** complete

## Description

`post_calcul_absolute -yes` makes the results of `post_calcul` positive. It is
useful when only the size of a result matters, for example in a plot of a
quantity whose sign depends on the choice of the coordinate axes.

The record is read in `calcul.cc` by `calculate()`, which sets the switch for
each item of `post_calcul`, and it is applied by `calculate_modify()` to the
values of that item. The absolute value is taken last: after the factor of
[post_calcul_multiply](post_calcul_multiply.md) and after the bounds of
[post_calcul_limit](post_calcul_limit.md). All values of a multi-valued item,
for example the three values of `-prival`, are made positive.

## Syntax

```
post_calcul_absolute -yes
```

## Parameters

| Parameter | Meaning |
| --- | --- |
| `-yes` | Replace every calculated value by its absolute value. |
| `-no` | Leave the calculated values unchanged (default). |

## Example

A bar of length 1 whose right end moves 1 in the negative x direction, with one
`post_calcul` item:

```tochnog
echo -no
number_of_space_dimensions 1
materi_velocity
materi_displacement
materi_strain_total
materi_stress
end_initia
node 1 0
node 2 1
element 1 -bar2 1 2
group_type 0 -materi
group_materi_memory 0 -total_linear
bounda_dof 0 1 -velx
bounda_time 0 0. 0. 100. 0.
bounda_dof 1 2 -velx
bounda_time 1 0. -1. 100. -1.
post_calcul -materi_strain_total -average
post_calcul_absolute -yes
control_timestep 0 1. 1.
target_item 0 -node_dof_calcul 1 0
target_value 0 0.333333 1.e-4
end_data
```

The total strain is -1 in x, so its average is -0.333333 before the absolute
value. The target checks that the item `a_ept` written to `node_dof_calcul` is
+0.333333.

## Notes

- The switch applies to every item of `post_calcul`; it cannot be set for one
  item only.
- A run with all three modifiers applies them in the order factor
  ([post_calcul_multiply](post_calcul_multiply.md)), bounds
  ([post_calcul_limit](post_calcul_limit.md)), absolute value. A limit therefore
  acts on the signed product, not on the positive result.

## Differences with the Professional version

No known differences.

## See also

- [post_calcul_multiply](post_calcul_multiply.md)
- [post_calcul_limit](post_calcul_limit.md)
- [post_calcul_label](post_calcul_label.md)
