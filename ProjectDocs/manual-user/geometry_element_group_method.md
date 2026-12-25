# geometry_element_group_method

Sets the attachment rule of the `geometry_element_group` filter at the same index.

**Status:** complete

## Description

`geometry_element_group_method` belongs to the geometry with the same index as a [geometry_element_group](geometry_element_group.md) record and selects how strictly a node must be attached to the listed element groups. Without the record the rule is `-any`.

- `-all`: the node must be a node of elements of every listed group and of no other group. A node that also belongs to an element outside the list, or that misses one of the listed groups, is not in the geometry.
- `-any` and `-only`: every element group of the node must be one of the listed groups. A node that belongs to an element outside the list is not in the geometry.

The rule only applies where a node is tested against the geometry (a coordinate test without a node is not filtered).

## Syntax

```
geometry_element_group     index group_0 [group_1 ...]
geometry_element_group_method index method
```

## Parameters

| Parameter | Meaning |
|---|---|
| `index` | Integer geometry index: the same index as the `geometry_element_group` record whose rule it sets. |
| `method` | `-all`, `-any` or `-only`; default `-any` when the record is absent. |

- The record holds one integer keyword value after the index (`db_records.cc`). It is only accepted at an index that also carries a `geometry_element_group` record.
- The method value is not range-checked: every value other than `-all` is treated like `-any`.

## Example

```tochnog
echo -no
number_of_space_dimensions 2
materi_velocity
materi_displacement
materi_stress
condif_temperature
end_initia
node 1 0. 0.
node 2 1. 0.
node 3 2. 0.
node 4 0. 1.
node 5 1. 1.
node 6 2. 1.
element 1 -quad4 1 2 5 4
element 2 -quad4 2 3 6 5
element_group 1 0
element_group 2 1
group_type 0 -materi -condif
group_type 1 -materi -condif
group_materi_elasti_young 0 1000.
group_materi_elasti_poisson 0 0.3
group_materi_memory 0 -total_linear
group_materi_elasti_young 1 1000.
group_materi_elasti_poisson 1 0.3
group_materi_memory 1 -total_linear
group_condif_density 0 1.
group_condif_capacity 0 1.
group_condif_conductivity 0 1.
group_condif_density 1 1.
group_condif_capacity 1 1.
group_condif_conductivity 1 1.
geometry_line 1 0. 1. 2. 1. 1.e-6
geometry_element_group 1 0 1
geometry_element_group_method 1 -all
bounda_dof 0 -node 1 -temp
bounda_dof 1 -geometry_line 1 -temp
bounda_time 1 0. 10. 100. 10.
control_timestep 0 1. 1.
end_data
```

The geometry line lies on y = 1 and groups 0 and 1 are both listed. Only node 5, which is a node of a group 0 element and of a group 1 element, belongs to both listed groups, so with `-all` only node 5 gets temperature 10 and the temperature of the other nodes is interpolated.

## Notes

- `geometry()` in `geometry.cc` reads the record together with the `geometry_element_group` filter.
- The `-any` and `-only` rules are the same in this implementation; the rule that a node with an element outside the listed groups is excluded also reproduces the measured behaviour of the Professional binary.
- The method record of `geometry_element_geometry` (see [geometry_options_2026](geometry_options_2026.md)) is a separate record for a different node filter.

## Differences with the Professional version

None known.

## See also

- [geometry_element_group](geometry_element_group.md)
- [geometry_options_2026](geometry_options_2026.md)

## History

The record was added on 2026-09-04 together with `geometry_element_group`.
