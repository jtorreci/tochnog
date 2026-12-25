# post_calcul_apparent_total

Selects whether the apparent Young modulus and Poisson ratio of `post_calcul` are
determined from the total values or from the increment of the last time step.

**Status:** complete

## Description

The operators `-young_apparent` and `-poisson_apparent` of `post_calcul` report
the elastic constants that the stress and strain state of a node implies. With
`post_calcul_apparent_total -yes` the total stresses and the total strains
(`materi_strain_total`) are used. With `-no` (default) the increment of the last
time step is used: the difference between the current node dofs and the state of
the node at the start of that step, which the program keeps in
`node_dof_previous_step`.

The determination is in `calcul.cc` (`calculate_operat()`), on the
`-materi_stress` matrix item. The mean stress `p` and the volumetric strain
`eps_v` give the bulk modulus `K = p / eps_v`. The deviatoric stress
`q = sqrt(1.5 s:s)` and the deviatoric strain `eps_q = sqrt(2/3 e:e)` give the
shear modulus `G = q / (3 eps_q)`. From these, `E = 9 K G / (3 K + G)` and
`nu = (3 K - 2 G) / (2 (3 K + G))`.

The total strain is read from `materi_strain_total`, which must be one of the
initial dofs of the `initia` block. Without it no strain is available and both
operators report 0.

## Syntax

```
post_calcul_apparent_total -yes
```

## Parameters

| Parameter | Meaning |
| --- | --- |
| `-yes` | Use the total stresses and the total strains. |
| `-no` | Use the increment of the last time step (default). |

## Example

A bar of length 1 with Young modulus 1 and zero Poisson ratio, compressed by 1
in x:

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
group_materi_elasti_young 0 1.
group_materi_elasti_poisson 0 0.
bounda_dof 0 1 -velx
bounda_time 0 0. 0. 100. 0.
bounda_dof 1 2 -velx
bounda_time 1 0. -1. 100. -1.
post_calcul -materi_stress -young_apparent -materi_stress -poisson_apparent
post_calcul_apparent_total -yes
control_timestep 0 1. 1.
target_item 0 -node_dof_calcul 1 -young_apparent
target_value 0 1. 1.e-6
end_data
```

The total strain and the total stress are both -1 in x, so the state is uniaxial
with `E = 1` and `nu = 0`. The result items `young_apparent` and
`poisson_apparent` are 1 and 0; the target checks the first. In this single-step
input the incremental default gives the same values, because the state at the
start of the step is zero.

## Output

One value per item: `young_apparent` and `poisson_apparent`, in the order in
which they appear in `post_calcul`, written to `node_dof_calcul`,
`post_point_dof_calcul` and the other calculated records. A value that cannot be
determined is 0.

## Notes

- The value is 0 when `K` or `G` cannot be determined, for example when the
  volumetric strain or the deviatoric strain is zero (inside the threshold
  `TINY`, 1.e-20 in `tochnog.h`).
- On an item that is not a matrix the operator stops with a data error for
  `post_calcul`.
- The factor, bound and absolute value of [post_calcul_multiply](post_calcul_multiply.md),
  [post_calcul_limit](post_calcul_limit.md) and
  [post_calcul_absolute](post_calcul_absolute.md) act on the reported values as
  on any other item.

## Differences with the Professional version

No known differences.

## See also

- [post_calcul_limit](post_calcul_limit.md)
- [post_calcul_multiply](post_calcul_multiply.md)
- [post_calcul_label](post_calcul_label.md)
