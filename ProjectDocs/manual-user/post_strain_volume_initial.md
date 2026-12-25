# post_strain_volume_initial

Holds the initial volume of a `strain_volume` set, computed from the input coordinates before the calculation.

**Status:** complete

## Description

`post_strain_volume_initial` is an output record. It holds the volume of the
elements of the `strain_volume` set with the same index, computed from the
node coordinates of the input before the first step. The set is defined by
the selector records `strain_volume_element`,
`strain_volume_element_group` and `strain_volume_geometry`; see
[strain_volume_element](strain_volume_element.md).

The value is computed by `strain_volume_setup` in `materi.cc`, which
`input.cc` calls after the input part is read, and it is used in two places:

- for an absolute table (`strain_volume_absolute_time`) the prescribed
  volume increase is divided by the initial volume to give the volume strain
  of the set;
- `post_strain_volume_relative` is `100 * post_strain_volume_absolute /
  post_strain_volume_initial`, computed by `post_count_data_volume` in
  `post.cc`, and 0 when the initial volume is not positive.

Only isoparametric elements of a `-materi` group belong to a set. A set
element whose group has a large deformation memory stops the input; see
[strain_volume_element](strain_volume_element.md).

## Syntax

The record is an output; the input records that define the set are:

```
strain_volume_relative_time <index> <time_0> <percentage_0> ...
strain_volume_absolute_time <index> <time_0> <volume_0> ...
strain_volume_element       <index> <element_0> <element_1> ...
strain_volume_element_group <index> <element_group_0> ...
strain_volume_geometry      <index> <geometry_item> <geometry_index>
```

A value of the output record is read with `target_item` or `control_print`,
for example `target_item <n> -post_strain_volume_initial <index> 0`.

## Parameters

| Parameter | Meaning |
| --- | --- |
| `<index>` | Index of the `strain_volume` set; the initial volume is stored under the same index. |
| `<value>` | Initial volume of the set: the sum of the volumes of its elements at the node coordinates of the input. |

## Example

A unit square with a relative volume-strain table, whose initial volume is
checked:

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
group_materi_elasti_poisson 0 0
group_materi_memory 0 -total_linear
bounda_dof 0 1 -velx
bounda_dof 1 3 -velx
bounda_dof 2 1 -vely
bounda_dof 3 2 -vely
bounda_time 0 0 0 1 0
bounda_time 1 0 0 1 0
bounda_time 2 0 0 1 0
bounda_time 3 0 0 1 0
strain_volume_relative_time 0 0. 0. 1. 1.
control_timestep 0 1 1
target_item 0 -post_strain_volume_initial 0 0
target_value 0 1. 1.e-9
end_data
```

The only element is the unit square and no element selector is given, so
the set holds that element and `post_strain_volume_initial` is 1. The run
also reports `post_strain_volume_absolute` 0.0066667 and
`post_strain_volume_relative` 0.666667 for the one percent volume strain of
the table.

## Output

`post_strain_volume_initial` has one value per index. The same index has
`post_strain_volume_absolute`, the summed current volume increase of the
set, and `post_strain_volume_relative`, the percentage of `post_strain_volume_absolute`
with respect to the initial volume.

## Notes

- The value is computed once, before the first step, and does not change
  during the calculation.
- The set can be empty, for example when the selectors do not overlap. The
  initial volume is then 0 and the absolute and relative results are 0.

## Differences with the Professional version

The initial value equals the Professional version. The differences of the
`strain_volume` family belong to the selection and to the input checks and
apply to this record through the set: an element list selects every listed
element in the GNU and only the first one in the Professional, two tables in
one index are an input error in the GNU, and a large deformation memory is an
input error in the GNU. Rows `STRAIN-VOLUME-ELEMENT-LIST`,
`STRAIN-VOLUME-BOTH-TABLES` and `STRAIN-VOLUME-LARGE-DEFORMATION` of
[DIVERGENCES-PROFESSIONAL.md](../DIVERGENCES-PROFESSIONAL.md). See
[strain_volume_element](strain_volume_element.md).

## See also

- [strain_volume_element](strain_volume_element.md)
