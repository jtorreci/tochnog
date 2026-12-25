# post_calcul_k0

The `-k0` operator of `post_calcul` gives the earth-pressure coefficient at rest
of the resolved stress state of a node.

**Status:** complete

## Description

`post_calcul -materi_stress -k0` reports the ratio of the average horizontal
normal stress to the vertical normal stress. In geotechnical post-processing it
is the coefficient `k0` of a laterally confined state, where the horizontal
stress follows from the vertical one.

The operator is implemented in `calcul.cc` (`calculate_operat()`); `-k0` is a
name entry in `db_records.cc`, resolved by the input reader like `-prival`. The
matrix of `-materi_stress` is read as:

- 1D: `0.5 * (sigyy + sigzz) / sigxx`,
- 2D: `0.5 * (sigxx + sigzz) / sigyy`,
- 3D: `0.5 * (sigxx + sigyy) / sigzz`.

When the vertical normal stress is (almost) zero, `|sigma_vertical| <= TINY`
with `TINY` 1.e-20 in `tochnog.h`, the result is 0 instead of a division by
zero. The operator needs a matrix item; on a scalar or vector item `post_calcul`
stops with a data error.

## Syntax

```
post_calcul -materi_stress -k0
```

## Parameters

| Parameter | Meaning |
| --- | --- |
| `-materi_stress` | The stress matrix the operator works on. |
| `-k0` | Operator: ratio of the average horizontal to the vertical normal stress. |

## Example

A unit square with the horizontal velocity fixed at every node, the bottom edge
held in y and the top edge moved up by 1:

```tochnog
echo -no
number_of_space_dimensions 2
materi_velocity
materi_displacement
materi_stress
end_initia
node 1 0 0
node 2 1 0
node 3 0 1
node 4 1 1
element 1 -quad4 1 2 3 4
group_type 0 -materi
group_materi_elasti_young 0 1
group_materi_elasti_poisson 0 0.2
group_materi_memory 0 -total_linear
bounda_dof 0 -all -velx
bounda_dof 1 1 -vely
bounda_dof 2 2 -vely
bounda_dof 3 3 -vely
bounda_dof 4 4 -vely
bounda_time 0 0 0 1 0
bounda_time 1 0 0 1 0
bounda_time 2 0 0 1 0
bounda_time 3 0 1 1 1
bounda_time 4 0 1 1 1
post_calcul -materi_stress -k0
control_timestep 0 1 1
target_item 0 -node_dof_calcul 1 -k0_sig
target_value 0 0.25 1.e-6
end_data
```

The deformation is uniaxial vertical strain with zero horizontal strain. The
item `k0_sig` is 0.25 at every node; the target checks node 1.

## Output

One scalar per node and post point, item name `k0_sig`, in `node_dof_calcul` and
`post_point_dof_calcul` (and the other calculated records). The name `k0_sig`
can be used as the item label of a `target_item`, as in the example.

## Notes

- The operator is not a record of its own: `-k0` is written inside `post_calcul`
  next to the unknown it works on.
- In 1D the two transverse normal stresses enter through their average, as in
  the 2D and 3D forms.

## Differences with the Professional version

No known differences.

## See also

- [post_calcul_label](post_calcul_label.md)
- [post_calcul_multiply](post_calcul_multiply.md)
- [post_calcul_absolute](post_calcul_absolute.md)
