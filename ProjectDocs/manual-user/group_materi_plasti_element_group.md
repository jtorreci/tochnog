# group_materi_plasti_element_group

Reserved record for frictional slip of a granular material next to other materials.

**Status:** partial: the record is registered and parsed, but no reading routine consumes it yet.

## Description

`group_materi_plasti_element_group` is intended for a granular element group whose strength would be
reduced where its elements touch elements of harder materials, such as concrete or steel. The record
stores the element-group indices of those neighbouring hard materials. In this program the values
are kept in the database and no other routine reads them: there is no neighbour search and no
reduction of friction angle, cohesion or dilatancy. The record has no effect on the calculation in
its current state.

## Syntax

```
group_materi_plasti_element_group index group_0 [group_1 ...]
```

`index` is the integer element-group index of the granular material. `group_0`, `group_1`, ... are
the integer element-group indices of the neighbouring materials. The record is an integer,
variable-length list after the group index (`db_records.cc` `db_records_initialize()`:
`type` `INTEGER`, `data_length` `DATA_ITEM_SIZE`, `fixed_length` `0`, class `MATERI`, required class
`GROUP_TYPE`).

## Parameters

| Parameter | Meaning |
|---|---|
| `index` | Integer element-group index of the granular material. |
| `group_k` | Integer element-group index of a neighbouring hard material. The values are stored and currently ignored. |

There is no default record. Without the record no data is stored; with the record the stored values
still do not change the calculation.

## Example

A single elastic bar with `E = 1000` is stretched by `0.001` in one step. The record is supplied for
group `0` and lists group `1`; the target checks that the elastic stress is the unchanged `sigxx = 1`
because the record has no consumer yet.

```tochnog
echo -no
number_of_space_dimensions 1
materi_velocity
materi_displacement
materi_strain_total
materi_stress
end_initia
node 1 0.
node 2 1.
element 1 -bar2 1 2
bounda_dof 0 1 -velx
bounda_time 0 0. 0. 1. 0.
bounda_dof 1 2 -velx
bounda_time 1 0. 0.001 1. 0.001
group_type 0 -materi
group_materi_memory 0 -total_linear
group_materi_elasti_young 0 1000.
group_materi_plasti_element_group 0 1
control_timestep 0 1. 1.
target_item 0 -node_dof 1 -sigxx
target_value 0 1. 1.e-9
end_data
```

## Notes

- `db_records.cc` `db_records_initialize()` defines the record name, type and length. A search of the
  source for `GROUP_MATERI_PLASTI_ELEMENT_GROUP` finds it only in the record table, the enum in
  `tochnog.h` and the database initialization; no plasticity or group routine reads it.
- The companion record is
  [group_materi_plasti_element_group_factor](group_materi_plasti_element_group_factor.md).
- The metadata comment in `db_records.cc` describes the intended model: reduction of `phi`,
  `phi_flow` and `c` (and equivalent parameters of other laws) with a default factor `2/3` for a
  granular element that is a direct neighbour of a listed group. That reduction is not implemented
  here.
- The record is accepted in a normal input and does not stop the run; it is simply stored. Do not
  rely on it for a strength reduction until a reading routine and a verification test exist.

## Differences with the Professional version

This record is not yet consumed. The neighbour-based reduction and the default factor `2/3` described
for the Professional version are therefore absent here. No measured comparison or
`DIVERGENCES-PROFESSIONAL.md` row exists for this pending item.

## See also

- [group_materi_plasti_element_group_factor](group_materi_plasti_element_group_factor.md)
- [group_materi_plasti_bounda](group_materi_plasti_bounda.md)
- [element_group_apply](element_group_apply.md)

## History

The record was registered with the keyword table; its reading routine and behaviour remain pending.
