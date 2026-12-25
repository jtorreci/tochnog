# sine_load_layout

Defines the record layout shared by the `*_sine` time-factor records.

**Status:** complete

## Description

The `*_sine` records multiply a companion load record by a sum of sine functions of time. The record index is the index of the companion load record. For a term with frequency `f` and amplitude `a` the factor is `a * sin(2*pi*f*t)`; the total factor is the sum over all `(f, a)` pairs in the record.

For the load records in the table below, the window is checked at the end of the step, `t = time_current + dtime`: the factor is applied while `start_time < t <= end_time` and is 0 outside that window. The exception is `force_volume_sine`, whose layout has no `end_time`; it is applied while `t > start_time`.

All records in the table are variable-length `DOUBLE_PRECISION` records in `db_records.cc` (data length `DATA_ITEM_SIZE`, fixed length 0) and carry one record per load index. The `force_edge_*` and `force_volume_*` spellings are accepted aliases of the `force_element_*` records in `database.cc`.

| Record (alias) | Companion load | Reader |
|---|---|---|
| `force_element_edge_sine` (`force_edge_sine`) | `force_element_edge` (`force_edge`) | `area.cc`, `area()` |
| `force_element_edge_normal_sine` (`force_edge_normal_sine`) | `force_element_edge_normal` (`force_edge_normal`) | `area.cc`, `area()` |
| `force_element_edge_projected_sine` (`force_edge_projected_sine`) | `force_element_edge_projected` (`force_edge_projected`) | `area.cc`, `area()` |
| `groundflow_flux_edge_normal_sine` | `groundflow_flux_edge_normal` | `area.cc`, `area()` |
| `condif_heat_edge_normal_sine` | `condif_heat_edge_normal` | `area.cc`, `area()` |
| `condif_heat_volume_sine` | `condif_heat_volume` | `condif.cc`, `condif()` |
| `force_element_volume_sine` (`force_volume_sine`) | `force_element_volume` (`force_volume`) | `force.cc`, `force_element_volume_set()` |

[bounda_sine](bounda_sine.md) uses the same layout for `bounda_dof` and `bounda_force`.

## Syntax

For the edge records, `condif_heat_volume_sine` and `force_element_volume_sine` except the volume form below:

```
<keyword> <index> <start_time> <end_time> <freq_0> <amp_0> [<freq_1> <amp_1> ...]
```

For `force_element_volume_sine` (`force_volume_sine`) there is no `end_time`:

```
force_volume_sine <index> <start_time> <freq_0> <amp_0> [<freq_1> <amp_1> ...]
```

`index` matches the companion load record. The number of pairs is `(length - 2) / 2` for the records with `end_time` and `(length - 1) / 2` for the volume record.

## Parameters

| Parameter | Meaning |
|---|---|
| `index` | INTEGER, index of the companion load record. Required. |
| `start_time` | DOUBLE, time; the factor is zero before it and applies for `t > start_time` at the end of the step. |
| `end_time` | DOUBLE, time; the factor applies through `end_time` inclusive. Not present in `force_volume_sine`. |
| `freq_i` | DOUBLE, frequency in cycles per time unit of term `i`. |
| `amp_i` | DOUBLE, dimensionless amplitude of term `i`. |

## Example

A constant edge force factor of 3 from a frequency-0 sine term on an edge force. The factor applies for `0 < t <= 10` and moves node 2 to `disx = 3.e-3`.

```tochnog
(
An edge load with a sine time factor.
)
echo -no
number_of_space_dimensions 2
materi_velocity
materi_displacement
materi_strain_total
materi_stress
end_initia
node 1 0. 0.
node 2 1. 0.
node 3 0. 1.
node 4 1. 1.
element 1 -quad4 1 2 3 4
group_type 0 -materi
group_materi_elasti_young 0 1.e3
group_materi_elasti_poisson 0 0.
group_materi_memory 0 -total_linear
geometry_line 1 1. 0. 1. 1. 1.e-3
geometry_line 2 0. 0. 0. 1. 1.e-3
geometry_line 3 0. 0. 1. 0. 1.e-3
bounda_dof 1 -geometry_line 2 -velx
bounda_dof 2 -geometry_line 3 -vely
force_edge 1 1. 0.
force_edge_geometry 1 -geometry_line 1
force_edge_sine 1 0. 10. 0. 3.
control_timestep 10 0.1 1.
target_item 1 -node_dof 2 -disx
target_value 1 3.e-3 1.e-12
end_data
```

## Notes

A frequency of 0 contributes its amplitude as a constant for the edge records, `condif_heat_edge_normal_sine` and `bounda_sine`. For `force_element_volume_sine` and `condif_heat_volume_sine` a frequency of 0 contributes 0.

The `*_sine` record takes precedence over the `*_time` and `*_time_file` records of the same index in `area.cc`, `condif.cc` and `force.cc`.

A record with too few values to hold one pair has no sine terms, so its factor is 0 while the window is active.

## Differences with the Professional version

No known differences.

## See also

- [bounda_sine](bounda_sine.md)
- [groundflow_flux_edge_normal](groundflow_flux_edge_normal.md)
- [condif_heat_edge_normal](condif_heat_edge_normal.md)
- [condif_heat_volume](condif_heat_volume.md)
- [force_edge_projected](force_edge_projected.md)

## History

- The records were changed to the layout with `start_time` and `end_time`, and the frequency-0 rule was aligned with the Professional version.
