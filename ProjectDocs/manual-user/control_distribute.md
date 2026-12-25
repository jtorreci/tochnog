# control_distribute

Draws random normal or lognormal values for group data per element, or replaces selected values of node-like records, at every step of a control index.

**Status:** complete

## Description

`control_distribute` applies a random field at the start of every step of the
control index with the same index. `distribute()` in `distri.cc` is called from
`step_start()` in `top.cc`, after `data()` and before the element assembly, and
redraws the field at each step.

For a `group_*` data item the record itself is not changed. The program stores
per-element deviations in `ELEMENT_DISTRIBUTE` and `ELEMENT_DISTRIBUTE_VALUES`,
and `get_group_data()` in `group.cc` adds them when the record is read for an
element, so the effective value is the drawn value. Several distribution records
on the same elements keep one `(item, number)` pair each and stay active
together; a later record on the same item and value number replaces that pair,
and the record redraws its own pairs at every step of its control index.

For a node-like data item the drawn value replaces the selected value slot of
each active record, for example an initial nodal temperature or a node
coordinate. The 4-value layout is the Professional form. The legacy GNU layout
uses triplets and a `control_distribute_values` record of deltas; both layouts
are accepted.

## Syntax

```
control_distribute <index> <-normal|-lognormal> <data_item> <data_item_index> <data_item_number>
control_distribute_parameters <index> <mean> <std>
control_distribute_seed <index> <seed>
control_distribute_correlation_length <index> <length_0> [<length_1> [<length_2>]]
control_distribute_correlation_distance <index> <distance>
control_distribute_minimum_maximum <index> <minimum> <maximum>

control_distribute <index> <type> <data_item> <data_item_number> [<type> <data_item> <data_item_number> ...]
control_distribute_values <index> <delta_0> [<delta_1> ...]
```

`control_distribute` is an `INTEGER` control record with data length
`DATA_ITEM_SIZE`, fixed length 0 and data class `CONTROL`, indexed by the
control index (`db_records.cc`). A record with exactly 4 values selects the
4-value layout; otherwise it selects the legacy triplet layout.

The companion records of the 4-value layout are `DOUBLE_PRECISION` control
records at the same index: `control_distribute_parameters` (length 2),
`control_distribute_seed` (length 1), `control_distribute_correlation_length`
(length `MDIM`, fixed length 0), `control_distribute_correlation_distance`
(length 1), `control_distribute_minimum_maximum` (length 2). The separate
`control_distribute_values` record (data length `DATA_ITEM_SIZE`, fixed length 0)
belongs to the legacy triplet layout, not the 4-value layout. These companion
records have metadata `data_required` pointing to `control_distribute`; the 4-value
layout also reads `control_distribute_parameters` with `db_get()`, so its
absence stops the run at the control index.

## Parameters

4-value layout:

| Parameter | Meaning |
|---|---|
| `index` | Control index, the same index as the `control_timestep` record whose steps are distributed. |
| `distribution_type` | `-normal` or `-lognormal`. An unknown type stops with a database error. |
| `data_item` | A `group_*` data item name or a node-like data item name, written with leading minus, for example `-group_materi_elasti_young`, `-node_dof` or `-node`. |
| `data_item_index` | For a `group_*` item: the group index, or `-all` for every element whose group has the item record active. Ignored for a node-like item, where all active indices of the item are processed. |
| `data_item_number` | Zero-based value slot in the target record. For a group item it must be within the record length. For a node-like item a negative dof label such as `-temp` is resolved through `DOF_LABEL`, and for a record whose length equals `npuknwn` the position is divided by `nder`. |

Companions of the 4-value layout, all at the same index:

| Record | Meaning |
|---|---|
| `control_distribute_parameters` | Required. Two values: mean and standard deviation of the distributed value itself. A negative standard deviation stops with an error; for `-lognormal` a non-positive mean stops with an error. |
| `control_distribute_seed` | Optional scalar. The code uses `-(abs((long int)seed))-1` as the initial generator state, so equal seeds reproduce identical fields. Without it the draw sequence is not controlled by the input. |
| `control_distribute_correlation_length` | Optional 1 to `ndim` lengths, one per direction. Missing directions repeat the first length. A first length larger than `1.e12` makes a constant field, where every entity gets the same draw. |
| `control_distribute_correlation_distance` | Optional scalar; default four times the largest correlation length. Pairs farther apart than this physical distance get zero correlation weight. |
| `control_distribute_minimum_maximum` | Optional two values, `minimum` and `maximum`; the drawn value is clamped to this interval. Default: no clamp (`-DBL_MAX` to `DBL_MAX`). |

Legacy triplet layout:

| Parameter | Meaning |
|---|---|
| `triplet` | Three values repeated: `<type> <data_item> <data_item_number>`. `type` is `-uniform` or `-normal`; any other type stops with an error. |
| `control_distribute_values` | Required in this layout: one value per triplet. The record length must equal three times the number of values, otherwise the run stops with `Error: lengths of CONTROL_DISTRIBUTE and CONTROL_DISTRIBUTE_VALUES do not match.` |
| uniform delta | `delta = value * U - 0.5 * value`, uniform between `-value/2` and `+value/2` (the record value is the full width). |
| normal delta | `delta = value * z`, normal with standard deviation `value`. |

In the legacy layout the delta is added to the current record value: for a group
item it is stored per element and added in `get_group_data()`, and for a
node-like item it is added to the selected slot. For the `node` item, a node
whose index has an active `node_boundary` record gets a zero delta. The legacy
branch reads only `control_distribute` and `control_distribute_values`; the
other companions belong to the 4-value layout.

## Example

Two `-quad4` elements in group 0 share Young's modulus 1000. The distribution
draws a normal value with mean 1000 and standard deviation 50, seed 7, on value
0 at control index 10. The targets report the per-element deviations from the
record value, 35.4136 and -21.3726, which give effective moduli 1035.4136 and
978.6274:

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
control_distribute  10  -normal -group_materi_elasti_young 0 0
control_distribute_parameters  10  1000 50
control_distribute_seed  10  7
control_timestep  10  0.1 0.1
element  1  -quad4 1 2 3 4
element  2  -quad4 5 6 7 8
element_group  1  0
element_group  2  0
group_materi_density  0  1
group_materi_elasti_poisson  0  0
group_materi_elasti_young  0  1000
group_materi_memory  0  -updated_without_rotation
group_type  0  -materi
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
target_item  1  -element_distribute_values 1 0
target_item  2  -element_distribute_values 2 0
target_value  1  35.4136 0.01
target_value  2  -21.3726 0.01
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
  `distribute()` and `distribute_element_set()` in `distri.cc` draw and store
  the values; `step_start()` in `top.cc` calls `distribute()` at each step
  start; `get_group_data()` in `group.cc` adds the per-element deviations to
  the group record values.
- For a correlated field the code draws independent standard normals and
  combines them with weights `exp(-d_eff)` inside the correlation distance,
  normalized to unit variance. Element centroids are used as coordinates for
  group items and node coordinates for items of the `NODE` class.
- For `-lognormal` the mean and standard deviation are those of the value
  itself, converted to the underlying normal by
  `sigma_ln = sqrt(log(1 + (std/mean)^2))` and
  `mu_ln = log(mean) - 0.5*sigma_ln^2`; the draw is
  `exp(mu_ln + sigma_ln*z)`.
- A missing `control_distribute_parameters` in the 4-value layout stops with a
  database error. A legacy triplet record with a value count that does not
  match its `control_distribute_values` stops with the length message above.

## Differences with the Professional version

- The random sequence for `-normal` is generated by the GNU generator and
  differs from the Professional sequence; the result is a valid draw from the
  same distribution. See `DISTRI` in
  [DIVERGENCES-PROFESSIONAL.md](../DIVERGENCES-PROFESSIONAL.md).
- The internal per-element records `element_distribute` and
  `element_distribute_values` have a different layout: the GNU stores
  `(name, number)` pairs and deviations from the record value, whereas the
  Professional stores `(name, index, number)` triplets and absolute drawn
  values. The effective values agree for the same draw. See `DISTRI-RECORDS` in
  [DIVERGENCES-PROFESSIONAL.md](../DIVERGENCES-PROFESSIONAL.md).

## See also

- [control_timestep](control_timestep.md)
- [control_data_copy](control_data_copy.md)
