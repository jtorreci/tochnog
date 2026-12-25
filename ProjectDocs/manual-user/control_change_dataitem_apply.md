# control_change_dataitem_apply

Turns the `change_dataitem` records off for one control index.

**Status:** complete

## Description

At every step, `data()` in `data.cc` runs the `change_dataitem` records: it
evaluates each time table and writes the value into the target data item.
`control_change_dataitem_apply <index> -no` at a control index switches that
loop off for every step of that control index, so no `change_dataitem`,
`change_dataitem_time`, `change_dataitem_geometry` or `change_dataitem_time_method`
record takes effect while the index runs. Without the record, or with any
value other than `-no`, the changes are applied.

The record is useful when the same change records serve several phases of a
model and must be suppressed in one of them, or when a completed change must
not be repeated.

## Syntax

```
control_change_dataitem_apply <index> <-yes|-no>
```

One `INTEGER` value (`db_records.cc`, data class `CONTROL`) at the control
index.

## Parameters

| Parameter | Meaning |
|---|---|
| `index` | Control index, the same index as the `control_timestep` record. It is not the index of the `change_dataitem` record. |
| `-no` | Skip the whole `change_dataitem` loop at that control index. |
| `-yes` | Apply the changes (the default; values other than `-no` also apply them). |

## Example

A `-quad4` block in simple shear (every node held in y, bottom `velx` 0, top
`velx` 1, shear strain 0.2 at t = 0.2). A `change_dataitem` would raise the
Young's modulus from 1000 to 2000 at t = 0, but the switch at control index 0
is `-no`:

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
bounda_dof 0 1 2 3 4 -vely
bounda_dof 1 1 2 -velx
bounda_dof 2 3 4 -velx
bounda_time 0 0. 0. 100. 0.
bounda_time 1 0. 0. 100. 0.
bounda_time 2 0. 1. 100. 1.
change_dataitem 10 -group_materi_elasti_young 0 0 -use
change_dataitem_time 10 0. 2000. 100. 2000.
control_timestep 0 0.1 0.2
control_change_dataitem_apply 0 -no
post_point 1 0.5 0.5
target_item 1 -post_point_dof 1 -sigxy
target_value 1 100. 1.e-4
end_data
```

The target reports `sigxy` 100, the shear modulus E/2 = 500 times the shear
strain 0.2 of the unchanged modulus 1000. Without the switch the target would
read 200.

## Notes

- The whole loop is skipped, so the switch also suppresses the other records of
  the family at the same step.
- A change skipped in one control index is not stored anywhere: if a later
  control index runs without `-no`, the time table is evaluated again there at
  the then current time.
- An index without the record behaves as `-yes`.

## Differences with the Professional version

None known.

## See also

- [control_timestep](control_timestep.md)
- [change_dataitem_geometry](change_dataitem_geometry.md)
- [change_dataitem_time_method](change_dataitem_time_method.md)
