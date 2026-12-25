# post_calcul_size_tot

The `-size_tot` and `-size_dev` operators of `post_calcul` give the size of a
calculated matrix or vector.

**Status:** complete

## Description

`post_calcul` with `-size_tot` writes the root of the sum of the squares of the
components, `sqrt(Aij Aij)` for a matrix and `sqrt(Ai Ai)` for a vector. With
`-size_dev` the deviatoric part is used instead,
`Bij = Aij - delta_ij (A11 + A22 + A33) / 3`, and the result is `sqrt(Bij Bij)`;
`-size_dev` needs a matrix item.

Both operators are implemented in `calcul.cc` (`calculate_operat()`), on the
unknown and operator pair of the item. The input reader in `database.cc`
(`db_number()`) accepts `-size_tot` and `-sizetot`, `-size_dev` and `-sizedev`.

## Syntax

```
post_calcul -materi_strain_total -size_tot
post_calcul -materi_strain_total -size_dev
```

## Parameters

| Parameter | Meaning |
| --- | --- |
| `-size_tot` | Root of the sum of the squares of all components of the matrix or vector. |
| `-size_dev` | The same after removing the mean of the diagonal from the matrix; matrix items only. |

## Example

A bar of length 1 with a total strain of 1 in x:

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
bounda_time 1 0. 1. 100. 1.
post_calcul -materi_strain_total -size_tot -materi_strain_total -size_dev
control_timestep 0 1. 1.
target_item 0 -node_dof_calcul 1 -s_ept
target_value 0 1. 1.e-6
target_item 1 -node_dof_calcul 1 -sd_ept
target_value 1 0.816497 1.e-4
end_data
```

The strain matrix has one non-zero component, 1 in x. The size is 1 and the size
of the deviatoric part is `sqrt(2/3)` = 0.816497; the targets check both.

## Output

One scalar per node and post point for each item: the item names are `s_<unknown>`
for `-size_tot` and `sd_<unknown>` for `-size_dev`, for example `s_ept` and
`sd_ept` for `materi_strain_total` (see [post_calcul_label](post_calcul_label.md)).
The names can be used as item labels of a `target_item`.

## Notes

- On a scalar or vector item `-size_dev` stops with a data error for
  `post_calcul`; `-size_tot` works on matrices and vectors.

## Differences with the Professional version

No known differences.

## See also

- [post_calcul_label](post_calcul_label.md)
- [post_calcul_k0](post_calcul_k0.md)
- [post_calcul_multiply](post_calcul_multiply.md)

## History

Up to the F4 T6a revision of 2026-10-11 the GNU returned `1/sqrt(2)` of the
values above, as 0.707107 for a unit strain, because the size was multiplied by
0.5; inputs that expect those values are stale.
