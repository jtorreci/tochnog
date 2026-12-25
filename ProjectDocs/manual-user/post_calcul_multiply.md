# post_calcul_multiply

Multiplies each value that `post_calcul` calculates by its own factor.

**Status:** complete

## Description

`post_calcul_multiply factor_0 factor_1 ...` gives one multiplication factor per
item of `post_calcul`, which is useful to express a result in another unit or
with another definition.

An item is one unknown / operator pair of `post_calcul`; all values of a
multi-valued item, for example the three values of `-prival`, share the factor
of that item. The record is read in `calcul.cc` (`calculate()`) and applied in
`calculate_modify()`, before the bounds of
[post_calcul_limit](post_calcul_limit.md) and before the absolute value of
[post_calcul_absolute](post_calcul_absolute.md). A record that holds fewer
factors than there are items stops the run with `Error: post_calcul_multiply
needs a factor for each item of post_calcul.` and a data error for
`post_calcul_multiply`; values beyond the last item are ignored.

## Syntax

```
post_calcul_multiply factor_0 factor_1 ...
```

## Parameters

| Parameter | Meaning |
| --- | --- |
| `factor_i` | Factor of item i. |

## Example

A bar of length 1 with a total strain of -1 in x, so that the average is
-0.333333, multiplied by 2:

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
post_calcul_multiply 2.
control_timestep 0 1. 1.
target_item 0 -node_dof_calcul 1 0
target_value 0 -0.666667 1.e-4
end_data
```

The item `a_ept` is written as -0.666667; the target checks that value.

## Notes

- Without the record the factor of every item is 1.
- The record holds at most 300 factors, one for each of the at most 300 items of
  `post_calcul` (`MCALCUL_PAIRS` in `tochnog.h`).
- A short record is an error, it is not completed with factors of 1.

## Differences with the Professional version

The computed values are the same. For a short record the Professional prints
only `Error detected for data item : post_calcul_multiply`; the GNU prints a line
with the reason before it.

## See also

- [post_calcul_limit](post_calcul_limit.md)
- [post_calcul_absolute](post_calcul_absolute.md)
- [post_calcul_label](post_calcul_label.md)
