# post_calcul_limit

Bounds each value that `post_calcul` calculates to a lower and an upper value.

**Status:** complete

## Description

`post_calcul_limit lower_0 upper_0 lower_1 upper_1 ...` gives the allowed range
of every item of `post_calcul`. A result below `lower_i` is written as
`lower_i`, a result above `upper_i` is written as `upper_i`.

An item is one unknown / operator pair of `post_calcul`; all values of a
multi-valued item, for example the three values of `-prival`, share its pair. The
record is read in `calcul.cc` (`calculate()`) and applied in
`calculate_modify()`, after the factor of
[post_calcul_multiply](post_calcul_multiply.md) and before the absolute value of
[post_calcul_absolute](post_calcul_absolute.md). A record that gives fewer values
than two per item stops the run with `Error: post_calcul_limit needs a lower and
an upper value for each item of post_calcul.` and a data error for
`post_calcul_limit`; values beyond the last item are ignored.

## Syntax

```
post_calcul_limit lower_0 upper_0 lower_1 upper_1 ...
```

## Parameters

| Parameter | Meaning |
| --- | --- |
| `lower_i` | Lower limit of item i. |
| `upper_i` | Upper limit of item i. |

## Example

A bar of length 1 with a total strain of -1 in x, so that the average is
-0.333333, limited to the range -0.2 ... 0.2:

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
post_calcul_limit -0.2 0.2
control_timestep 0 1. 1.
target_item 0 -node_dof_calcul 1 0
target_value 0 -0.2 1.e-6
end_data
```

The average -0.333333 lies below the lower limit, so the item `a_ept` is
written as -0.2. The target checks that value.

## Notes

- Without the record the values are not bounded.
- The record holds at most 600 values, two for each of the at most 300 items of
  `post_calcul` (`2 * MCALCUL_PAIRS` in `tochnog.h`).
- A short record is an error, it is not completed with default limits.
- In a run that also has [post_calcul_multiply](post_calcul_multiply.md) and
  [post_calcul_absolute](post_calcul_absolute.md), the limit is applied to the
  product and the absolute value is taken afterwards.

## Differences with the Professional version

The computed values are the same. For a short record the Professional prints
only `Error detected for data item : post_calcul_limit`; the GNU prints a line
with the reason before it.

## See also

- [post_calcul_multiply](post_calcul_multiply.md)
- [post_calcul_absolute](post_calcul_absolute.md)
- [post_calcul_label](post_calcul_label.md)
