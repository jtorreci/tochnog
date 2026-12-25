# control_data_copy_index

Copies one record index of a data item to another record index at the start of each step of a control index, with an optional factor.

**Status:** complete

## Description

`control_data_copy_index` copies one record of `data_item_from` at `index_from`
to `data_item_to` at `index_to` in `data()` at the start of every step of the
control index, before the element assembly. An optional companion
`control_data_copy_index_factor` at the same index multiplies double-precision
values; without it the factor is 1. If the source index is not active, nothing
is copied.

The source and target must both be integer records or both be double-precision
records. Integer records are copied unchanged, and a factor other than 1 is
rejected. Double-precision records are multiplied by the factor when it differs
from 1. A variable-length target is written with the source length. For a
fixed-length target, a shorter source stops with a database error; a longer
source stops with `Length too small of <record>` and `Increase it and recompile.`
The target record at `index_to` is created or replaced. A typical use is to copy a calibrated
property from one group index to another, or between two data items that use
the same index.

The factor companion is optional; a factor record requires the main copy record
at the same index.

## Syntax

```
control_data_copy_index <index> <data_item_from> <index_from> <data_item_to> <index_to>
control_data_copy_index_factor <index> <factor>
```

`control_data_copy_index` is an `INTEGER` control record of length 4 with data
class `CONTROL`, indexed by the control index (`db_records.cc`).
`control_data_copy_index_factor` is a `DOUBLE_PRECISION` control record of
length 1 at the same index; its metadata requires `control_data_copy_index` at
the same index. The factor is optional and defaults to 1.0.

## Parameters

| Parameter | Meaning |
|---|---|
| `index` | Control index, the same index as the `control_timestep` record whose steps receive the copy. |
| `data_item_from` | Source data item name with leading minus. |
| `index_from` | Record index of the source item. It must be active, otherwise nothing is copied. |
| `data_item_to` | Target data item name with leading minus. |
| `index_to` | Target record index. |
| `factor` | Optional `control_data_copy_index_factor` scalar, default 1.0. For integer copies it must equal 1 within `1.e-20`; for double copies every value is multiplied by it. |

## Example

Two `-quad4` blocks in groups 0 and 1 start with Young's modulus 1000 and 500.
At control index 1 `control_data_copy_index` copies group 0 to group 1 with
factor 2, so group 1 becomes 2000. The targets report 1000 and 2000:

```tochnog
echo -no
number_of_space_dimensions 2
materi_velocity
materi_velocity_integrated
materi_stress
end_initia

bounda_time  0  0 0 100 0
bounda_time  1  0 0 100 0
bounda_unknown  0  -ra 1 2 5 6 -ra -vely
bounda_unknown  1  -ra 1 5 -ra -velx
control_data_copy_index  1  -group_materi_elasti_young 0 -group_materi_elasti_young 1
control_data_copy_index_factor  1  2
control_timestep  0  0.1 0.1
control_timestep  1  0.1 0.1
control_timestep  2  0.1 0.1
element  1  -quad4 1 2 3 4
element  2  -quad4 5 6 7 8
element_group  1  0
element_group  2  1
group_materi_density  0  1
group_materi_density  1  1
group_materi_elasti_poisson  0  0
group_materi_elasti_poisson  1  0
group_materi_elasti_young  0  1000
group_materi_elasti_young  1  500
group_materi_memory  0  -updated_without_rotation
group_materi_memory  1  -updated_without_rotation
group_type  0  -materi
group_type  1  -materi
node  1  0 0
node  2  1 0
node  3  1 1
node  4  0 1
node  5  25 0
node  6  26 0
node  7  26 1
node  8  25 1
options_convection   -no
options_inertia   -no
options_mesh   -fixed_in_space -fixed_in_space
options_processors   1
options_stabilization   -static
target_item  1  -group_materi_elasti_young 0 0
target_item  2  -group_materi_elasti_young 1 0
target_value  1  1000 0.001
target_value  2  2000 0.001
node_dof  1  0 0 0 0 0 0 0 0 0 0
node_dof  2  0 0 0 0 0 0 0 0 0 0
node_dof  3  0 0 0 0 0 0 0 0 0 0
node_dof  4  0 0 0 0 0 0 0 0 0 0
node_dof  5  0 0 0 0 0 0 0 0 0 0
node_dof  6  0 0 0 0 0 0 0 0 0 0
node_dof  7  0 0 0 0 0 0 0 0 0 0
node_dof  8  0 0 0 0 0 0 0 0 0 0
end_data
```

## Notes

- Implementation: metadata in `db_records_initialize()` (`db_records.cc`);
  `data()` in `data.cc` copies through the helper `data_copy_apply()`, and
  `step_start()` in `top.cc` calls `data()` at every step start.
- A mixed integer/double pair stops with a database error. Integer copies
  require a factor equal to 1; double copies multiply when the factor differs
  from 1. An inactive source index is skipped silently.
- `input_check_required()` in `input.cc` rejects
  `control_data_copy_index_factor` without `control_data_copy_index` at the
  same index when `check_combination` is `-yes` (the default);
  `check_combination -no` suppresses this metadata check. Without a factor record the main record copies with factor 1.

## Differences with the Professional version

None known.

## See also

- [control_data_copy](control_data_copy.md)
- [control_data_arithmetic](control_data_arithmetic.md)
- [control_data_activate](control_data_activate.md)
