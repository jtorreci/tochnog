# group_materi_plasti_element_group_factor

Reserved factor list for the granular element-group neighbour reduction.

**Status:** partial: the record is registered and parsed, but no reading routine consumes it yet.

## Description

`group_materi_plasti_element_group_factor` is the companion of
[group_materi_plasti_element_group](group_materi_plasti_element_group.md). It is intended to give a
strength-reduction factor for each listed neighbouring element group. In this program the record is
stored in the database and no other routine reads it: neither the factor list nor the default factor
`2/3` changes any material parameter. The record has no effect on the calculation in its current
state.

## Syntax

```
group_materi_plasti_element_group_factor index factor_0 [factor_1 ...]
```

`index` is the integer element-group index of the granular material. `factor_0`, `factor_1`, ... are
floating-point reduction factors. The record is a floating-point, variable-length list after the
group index (`db_records.cc` `db_records_initialize()`: `type` `DOUBLE_PRECISION`, `data_length`
`DATA_ITEM_SIZE`, `fixed_length` `0`, class `MATERI`, required record
`GROUP_MATERI_PLASTI_ELEMENT_GROUP`).

## Parameters

| Parameter | Meaning |
|---|---|
| `index` | Integer element-group index of the granular material. |
| `factor_k` | Floating-point reduction factor stored for a listed neighbour group. The values are currently ignored. |

The record requires the parent record `group_materi_plasti_element_group` for the same index. There
is no default factor applied in this program; without this record no factor is stored, and with it
the stored values still do not change the calculation.

## Example

The same elastic bar as on the parent page, now with both records: group `0` lists group `1` and
gives it the factor `0.5`. The target checks the unchanged elastic stress `sigxx = 1`; the supplied
factor has no effect because no routine reads the record yet.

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
group_materi_plasti_element_group_factor 0 0.5
control_timestep 0 1. 1.
target_item 0 -node_dof 1 -sigxx
target_value 0 1. 1.e-9
end_data
```

## Notes

- `db_records.cc` `db_records_initialize()` defines the record with `double` values, variable length
  and the required companion `group_materi_plasti_element_group`. A search of the source for
  `GROUP_MATERI_PLASTI_ELEMENT_GROUP_FACTOR` finds no reading routine.
- The parent record must be present for the same index; the database requirement is
  `data_required[GROUP_MATERI_PLASTI_ELEMENT_GROUP_FACTOR] = GROUP_MATERI_PLASTI_ELEMENT_GROUP`.
- The metadata comment in `db_records.cc` describes the intended use: override the planned default
  factor `2/3` per listed neighbour group. That matching rule and any reduction are not implemented
  here.
- The record is accepted in a normal input and does not stop the run; it is simply stored. Do not
  rely on it for a strength reduction until a reading routine and a verification test exist.

## Differences with the Professional version

This record is not yet consumed. The per-group factors and the default factor `2/3` described for
the Professional version are therefore absent here. No measured comparison or
`DIVERGENCES-PROFESSIONAL.md` row exists for this pending item.

## See also

- [group_materi_plasti_element_group](group_materi_plasti_element_group.md)
- [group_materi_plasti_bounda](group_materi_plasti_bounda.md)

## History

The record was registered with its parent; its reading routine and behaviour remain pending.
