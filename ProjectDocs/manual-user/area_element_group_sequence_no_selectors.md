# area_element_group_sequence_no_selectors

The time sequence of element groups written with the legacy
`area_element_group_sequence_elementgroup` record and no geometry or element
selector.

**Status:** partial: without a geometry or an element list the records are accepted but no element group is changed.

## Description

`area_element_group_sequence()` in `group.cc` changes element groups in time.
It runs at every time step (`step_start()` in `top.cc`), but not for a control
index that has no `control_timestep`. The record pair holds one
element group and one time per entry: an element selected by the record takes
the group of the last entry whose time is not later than the current time
(`TIME_CURRENT`).

A selector decides which elements are candidates: a geometry
(`area_element_group_sequence_geometry`), optionally narrowed to an element
type by `area_element_group_sequence_element`, or an element number list
(`area_element_group_sequence`). The element-type record cannot select
elements on its own, and the sequence family has no separate node-list record.
Without geometry or an element list the routine
still reads the group list and the time list, but its per-element match flag
starts at zero and only a geometry or an element list can set it, so no element
is re-grouped: the sequence is accepted, runs without an error, and leaves every
element in the group it already has.

The same table can also be written with the Professional name
`area_element_group_sequence_element_group`. When the legacy record is absent
at an index, the routine copies the Professional record to the legacy name
before it scans the indices, so both spellings behave the same.

## Syntax

```
area_element_group_sequence_elementgroup <index> <group_0> <group_1> ...
area_element_group_sequence_time        <index> <time_0>  <time_1>  ...
```

Both records are variable length at the same index. The group record holds
`INTEGER` element group numbers and the time record holds `DOUBLE_PRECISION`
times. Both must be present and must have the same number of values; `group.cc`
reads the time record with `db_get_check()`, which stops the run otherwise.

## Parameters

| Parameter | Meaning |
|---|---|
| `index` | Index of the sequence; both records and the selectors use it. |
| `group_i` | `INTEGER` element group number of entry i. |
| `time_i` | Time of entry i; the last entry whose time is not later than `TIME_CURRENT` gives the group. |

Records that turn the sequence into a working selector, same index:

| Record | Values |
|---|---|
| `area_element_group_sequence_geometry` | Two `INTEGER` values: geometry entity and geometry index. With it the element group is set inside that geometry. |
| `area_element_group_sequence_geometry_method` | One `INTEGER`: `-all`, `-any`, `-any_but_not_all` or a count N, as [area_element_group](area_element_group.md). Default `-all`. |
| `area_element_group_sequence` | Variable-length list of element numbers. Only these elements are candidates. |
| `area_element_group_sequence_element` | One element name token, for example `-quad4`, used together with the geometry. |
| `area_element_group_sequence_method` | One `INTEGER`, the selection method when no geometry method is given. |
| `area_element_group_sequence_interface` | One `INTEGER`; interface elements are skipped unless the value is `-yes`. |

## Example

One `-quad4` element in group 1 (modulus 1000). The sequence holds groups 1
and 2 (modulus 2000) at times 0 and 0.1, with no geometry and no element list:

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
element_group 1 1
group_type 1 -materi
group_type 2 -materi
group_materi_memory 1 -total_linear
group_materi_memory 2 -total_linear
group_materi_elasti_young 1 1000.
group_materi_elasti_young 2 2000.
group_materi_elasti_poisson 1 0.
group_materi_elasti_poisson 2 0.
area_element_group_sequence_elementgroup 0 1 2
area_element_group_sequence_time 0 0. 0.1
bounda_dof 0 1 2 -velx
bounda_dof 1 1 2 -vely
bounda_dof 2 3 4 -vely
bounda_time 0 0. 0. 100. 0.
bounda_time 1 0. 0. 100. 0.
bounda_time 2 0. -0.01 100. -0.01
post_point 1 0.5 0.5
control_timestep 0 0.05 0.15
target_item 1 -post_point_dof 1 -sigyy
target_value 1 -1.5 1.e-6
end_data
```

The target reports `sigyy` -1.5, the value of group 1 with modulus 1000 over
the whole 0.15 s: the switch to group 2 at t = 0.1 does not take place, so the
element keeps the modulus it started with.

## Output

When a sequence changes an element group, the routine also stores
the index of the sequence record in the internal record
`element_group_area_element_group_sequence_elementgroup`.

## Notes

- Both lists must have the same length; a mismatch, or a missing time record,
  stops the run with a database error naming the time record.
- The group of an element with no `element_group` record stays unset unless a
  selector matches it.
- The Professional manual (6.9) describes the selectorless form as moving the
  elements of group i-1 to group i at time i. In this version the selectorless
  form is accepted without an error but performs no re-grouping, as the
  example shows; add `area_element_group_sequence_geometry` or
  `area_element_group_sequence` to make the table act.

## Differences with the Professional version

The selectorless behavior is a known difference: the Professional manual (6.9) describes moving elements from group i-1 to group i at time i, whereas this version accepts the records but performs no re-grouping without geometry or an element list. This difference is not yet listed in [DIVERGENCES-PROFESSIONAL.md](../DIVERGENCES-PROFESSIONAL.md).

## See also

- [area_element_group](area_element_group.md)
- [element_group_apply](element_group_apply.md)
