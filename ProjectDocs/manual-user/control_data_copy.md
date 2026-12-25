# control_data_copy

Copies every active index of one data item to another at the start of each step of a control index, with an optional factor.

**Status:** complete

## Description

`control_data_copy` copies all active record indices of `data_item_from` to the
same indices of `data_item_to` in `data()` at the start of every step of the
control index. The copy is made before the element assembly of that step. An
optional companion `control_data_copy_factor` at the same index scales
double-precision values; without it the factor is 1.

The source and target must both be integer records or both be double-precision
records. Integer records are copied without scaling, and a factor other than 1
is rejected. Double-precision records are multiplied by the factor when it
differs from 1. A variable-length target is written with the source length.
For a fixed-length target, a shorter source stops with a database error; a
longer source stops with `Length too small of <record>` and `Increase it and
recompile.` Only source indices that are active are copied; a target record at
the same index is created or replaced.

A typical use is to copy a data item into another data item at the same indices,
for example `node_inertia` to `node_force` with factor -1 to replace inertia by
static nodal force. Use `control_data_copy_index` to copy between different group
indices. The factor companion is optional; if a factor record is present,
it requires the main copy record at the same index.

## Syntax

```
control_data_copy <index> <data_item_from> <data_item_to>
control_data_copy_factor <index> <factor>
```

`control_data_copy` is an `INTEGER` control record of length 2 with data class
`CONTROL`, indexed by the control index (`db_records.cc`).
`control_data_copy_factor` is a `DOUBLE_PRECISION` control record of length 1
at the same index; its metadata requires `control_data_copy` at the same index.
The factor is optional and defaults to 1.0.

## Parameters

| Parameter | Meaning |
|---|---|
| `index` | Control index, the same index as the `control_timestep` record whose steps receive the copy. |
| `data_item_from` | Source data item name with leading minus. |
| `data_item_to` | Target data item name with leading minus. |
| `factor` | Optional `control_data_copy_factor` scalar, default 1.0. For integer copies it must equal 1 within `1.e-20`; for double copies every value is multiplied by it. |

## Example

Two `-quad4` blocks in groups 0 and 1 start with Young's modulus 1000 and 500.
At control index 2 `control_data_copy` copies the whole Young's modulus record to
itself with factor 0.5, halving both active indices. The targets report 500 and
250:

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
control_data_copy  2  -group_materi_elasti_young -group_materi_elasti_young
control_data_copy_factor  2  0.5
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
target_value  1  500 0.001
target_value  2  250 0.001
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
  `data()` in `data.cc` copies with the helper `data_copy_apply()`, and
  `step_start()` in `top.cc` calls `data()` at every step start.
- A mixed integer/double pair stops with a database error. Integer copies
  require a factor equal to 1; double copies multiply when the factor differs
  from 1.
- `input_check_required()` in `input.cc` rejects
  `control_data_copy_factor` without `control_data_copy` at the same index
  when `check_combination` is `-yes` (the default); `check_combination -no`
  suppresses this metadata check. Without a factor record the main record copies with factor 1.

## Differences with the Professional version

None known.

## See also

- [control_data_copy_index](control_data_copy_index.md)
- [control_data_arithmetic](control_data_arithmetic.md)
- [control_data_activate](control_data_activate.md)
