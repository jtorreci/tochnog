# change_dataitem_time_method

Stores the inverse trigonometric angle of the time-table value of a
`change_dataitem`, for sine, cosine or tangent tables.

**Status:** complete

## Description

`change_dataitem_time` gives a value over time for a `change_dataitem`. With
`change_dataitem_time_method` the table is read as a trigonometric value and
the angle is what ends up in the data item: `-cosinus` stores `acos(val)`,
`-sinus` stores `asin(val)` and `-tangent` stores `atan(val)`, all in radians.
Without the record the table value is stored as it is.

The transform is applied in `data()` (`data.cc`) after the time table
(`table_xy()`) or the user time hook `change_dataitem_time_user` has produced a
value, and only when a value was found at the current time.

The typical use is a phi-c reduction: a Mohr-Coulomb group holds angles in
radians, the table is written with the tangent of the friction angle, and the
same ratio of reduction can be given for the tangent of the angle and for the
cohesion.

## Syntax

```
change_dataitem_time_method <index> <-cosinus|-sinus|-tangent>
```

One `INTEGER` value (`db_records.cc`) at the index of the `change_dataitem`
record and its `change_dataitem_time` table.

## Parameters

| Parameter | Meaning |
|---|---|
| `index` | Index of the `change_dataitem` and `change_dataitem_time` records. |
| `-cosinus` | Store `acos(val)` of the table value. |
| `-sinus` | Store `asin(val)` of the table value. |
| `-tangent` | Store `atan(val)` of the table value. |
| no record, or any other value | Store `val` unchanged (the default). |

## Example

A `-quad4` block in simple shear with a direct Mohr-Coulomb law whose cohesion
is 1 and whose friction angle starts at 30 degrees. The table holds the
tangent tan(30 deg) = 0.57735027 with `-tangent`, so the stored friction angle
stays 0.5236 radians and the sheared block carries the cohesion:

```tochnog
echo -no
number_of_space_dimensions 2
materi_velocity
materi_displacement
materi_strain_total
materi_stress
end_initia
node 1 0 0
node 2 1 0
node 3 1 1
node 4 0 1
element 1 -quad4 1 2 3 4
element_group 1 0
group_type 0 -materi
group_materi_memory 0 -total_linear
group_materi_elasti_young 0 1000.
group_materi_elasti_poisson 0 0.
group_materi_plasti_mohr_coul_direct 0 0.523598776206 1. 0.
group_materi_plasti_mohr_coul_direct_normal 0 0. 1. 0.
group_materi_plasti_tension_direct 0 1.e10
bounda_dof 0 1 2 3 4 -vely
bounda_dof 1 1 2 -velx
bounda_dof 2 3 4 -velx
bounda_time 0 0. 0. 100. 0.
bounda_time 1 0. 0. 100. 0.
bounda_time 2 0. 1. 100. 1.
change_dataitem 10 -group_materi_plasti_mohr_coul_direct 0 0 -use
change_dataitem_time 10 0. 0.57735027 100. 0.57735027
change_dataitem_time_method 10 -tangent
control_timestep 0 0.1 0.2
post_point 1 0.5 0.5
target_item 1 -post_point_dof 1 -sigxy
target_item 2 -group_materi_plasti_mohr_coul_direct 0 0
target_value 1 1. 1.e-5
target_value 2 0.5235988 1.e-3
end_data
```

The targets report `sigxy` 1.0, the cohesion of the law, and the stored first
value of `group_materi_plasti_mohr_coul_direct` 0.5235988 = atan(0.57735027):
the table held the tangent and the program stored the angle.

## Notes

- Only the value that the `change_dataitem` stores is transformed; the table
  itself is not changed.
- The transform is skipped when the time table finds no value at the current
  time, because then no change is applied at all.
- There is no range check: `acos` or `asin` of a value outside [-1, 1] gives a
  non-finite stored value.
- The method belongs to the `change_dataitem` index and works with `-use` and
  `-add` in the same way.

## Differences with the Professional version

None known.

## See also

- [change_dataitem_geometry](change_dataitem_geometry.md)
- [group_materi_plasti_mohr_coul_direct](group_materi_plasti_mohr_coul_direct.md)
- [post_point](post_point.md)
