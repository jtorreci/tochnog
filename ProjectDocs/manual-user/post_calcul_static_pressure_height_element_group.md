# post_calcul_static_pressure_height_element_group

Restricts each height region of `post_calcul_static_pressure_height` to one element group.

**Status:** complete

## Description

`post_calcul_static_pressure_height_element_group` couples the regions of
[post_calcul_static_pressure_height](post_calcul_static_pressure_height.md) to
element groups. It is useful when one model holds several layers of soil with
different water levels, or several structures with different reference heights.

The record has no index: it is a flat list, and the value at position i is
the element group to which height region i applies. The special value
`-all` makes that region valid for every element group. A node is served
by a region when the vertical coordinate of the node lies in the region and the
node belongs to an element of the element group of that region. The group of a
node is taken from the elements that contain it; a node of several groups
matches any of them.

The record is read by `groundflow_phreatic_coord()` in `groundfl.cc` together
with the height regions. Without the record every region applies to every node.

## Syntax

```
post_calcul_static_pressure_height <coord_min_0> <coord_max_0> <height_ref_0> [...]
post_calcul_static_pressure_height_element_group <group_0> <group_1> ...
```

## Parameters

| Parameter | Meaning |
| --- | --- |
| `group_i` | Element group of region i, or `-all` when region i applies to every element group. |

## Example

The ground column of
[post_calcul_static_pressure_height](post_calcul_static_pressure_height.md) with
the single region restricted to element group 0:

```tochnog
echo -no
number_of_space_dimensions 2
groundflow_pressure
materi_velocity
materi_displacement
materi_stress
end_initia
node 1 0 0
node 2 1 0
node 3 0 1
node 4 1 1
element 1 -quad4 1 2 3 4
groundflow_density 1.
force_gravity 0. -10.
group_type 0 -materi -groundflow
group_materi_memory 0 -total_linear
group_materi_elasti_young 0 100.
group_materi_density_groundflow 0 2. 2.
group_groundflow_permeability 0 1.e-5 1.e-5
bounda_dof 10 1 -topres
bounda_time 10 -10.
bounda_dof 20 1 -velx -vely
bounda_time 20 0.
bounda_dof 30 3 -velx
bounda_time 30 0.
bounda_dof 40 2 -velx
bounda_time 40 0.
bounda_dof 50 4 -velx
bounda_time 50 0.
post_calcul -groundflow_pressure -total_pressure -groundflow_pressure -static_pressure
post_calcul_static_pressure_height 0. 1. 1.
post_calcul_static_pressure_height_element_group 0
control_timestep 60 0.5 1.
target_item 0 -node_dof_calcul 1 -st_pres
target_value 0 -10. 1.e-6
end_data
```

The element belongs to group 0, so the region applies to node 1 and the target
finds a static pressure of -10.

## Notes

- The record has no index and needs a
  `post_calcul_static_pressure_height` record; without it the run stops with a
  data error.
- The values are listed in the order of the regions: the first value belongs to
  the first triple of the height record, the second to the second triple, and so
  on.
- A node whose vertical coordinate lies in a region that has no value in this
  record stops the run with a data error for
  `post_calcul_static_pressure_height_element_group`; values beyond the last
  region are ignored.
- A node in no region is not affected, and a region whose group does not match
  the node is skipped, so a later region with the same height interval but
  another group still applies.
- A post point has no element and therefore no element group; at a post point
  only regions with `-all` apply.
- The element group of an element is the index of its `element_group` record, or
  group 0 when the element has no record.

## Differences with the Professional version

No known differences.

## See also

- [post_calcul_static_pressure_height](post_calcul_static_pressure_height.md)
- [post_calcul_static_pressure](post_calcul_static_pressure.md)
- [groundflow_phreatic_level](groundflow_phreatic_level.md)
