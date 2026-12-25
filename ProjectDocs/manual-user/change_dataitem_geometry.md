# change_dataitem_geometry

Restricts a `change_dataitem` record to the elements of its group that lie in
a geometry, by moving those elements to a copy of the group.

**Status:** complete

## Description

A `change_dataitem` record changes a number of a data item at an index. With
`change_dataitem_geometry <index> ...` the change is limited to a region: only
the elements inside the geometry get the new value, the rest of the group keeps
the old one.

`data()` in `data.cc` does this by splitting the group. The first time the
change fires, it copies every `group_*` record of the target group index to a
new group index (the highest `group_type` record index plus one). It then moves
to that copy every element whose current group is the target group and all of
whose nodes lie in the geometry. From then on the change is applied to the
copied group only. The original group record still holds the old value, and
the elements outside the geometry stay in the original group with that value.
Element state (strains, stresses, history variables) is not touched by the
move.

This is the record to use for zone-wise parameter changes, for example
reducing the cohesion or a friction angle only under a footing, or lowering the
modulus of an excavated region.

## Syntax

```
change_dataitem_geometry <index> <geometry_item> <geometry_index>
```

One `INTEGER` record of length 2 (`db_records.cc`) with the same `<index>` as
the `change_dataitem` record it modifies.

## Parameters

| Parameter | Meaning |
|---|---|
| `index` | Index of the `change_dataitem` record; the geometry record is linked to it by this index. |
| `geometry_item` | Geometry entity name token, for example `-geometry_brick` or `-geometry_circle`. |
| `geometry_index` | Index of that geometry record. |

## Example

Two separate `-quad4` blocks in group 0 (Young's modulus 1000, Poisson 0) are
sheared: every node is held in y, the bottom nodes have `velx` 0 and the top
nodes `velx` 1. The brick covers only the first block; from t = 0 the modulus of
the elements inside the brick changes to 2000:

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
node 5 25 0
node 6 26 0
node 7 26 1
node 8 25 1
element 1 -quad4 1 2 3 4
element 2 -quad4 5 6 7 8
element_group 1 0
element_group 2 0
group_type 0 -materi
group_materi_memory 0 -total_linear
group_materi_elasti_young 0 1000.
group_materi_elasti_poisson 0 0.
geometry_brick 1 0.5 0.5 0. 1. 1. 1. 0.01
bounda_dof 0 1 2 3 4 5 6 7 8 -vely
bounda_dof 1 1 2 5 6 -velx
bounda_dof 2 3 4 7 8 -velx
bounda_time 0 0. 0. 100. 0.
bounda_time 1 0. 0. 100. 0.
bounda_time 2 0. 1. 100. 1.
change_dataitem 10 -group_materi_elasti_young 0 0 -use
change_dataitem_time 10 0. 2000. 100. 2000.
change_dataitem_geometry 10 -geometry_brick 1
control_timestep 0 0.1 0.2
post_point 1 0.5 0.5
post_point 2 25.5 0.5
target_item 1 -post_point_dof 1 -sigxy
target_item 2 -post_point_dof 2 -sigxy
target_value 1 200. 1.e-4
target_value 2 100. 1.e-4
end_data
```

The shear strain is 0.2 and the shear modulus E/2: the target reports `sigxy`
200 inside the brick (the copied group, modulus 2000) and 100 outside it (the
original group, modulus 1000).

## Notes

- The target data item must be a `group_*` record; a `change_dataitem` with
  another data item and this record stops with a database error naming the
  geometry record.
- Only elements whose nodes all lie in the geometry move to the copied group. A
  partially covered element keeps the original group and its value.
- The node test uses the initial coordinates (`node_start_refined`). A brick
  matches the box enlarged by its tolerance; for a closed entity such as a
  circle or a sphere the record matches the ring within the tolerance unless
  `geometry_projection_type <geometry_index> -project_inside` is given for that
  geometry.
- The copied group is created once per group index and remembered for the rest
  of the run; the same change in later steps keeps using it. The copied group
  appears in the database print with all the `group_*` records of the original.

## Differences with the Professional version

None known.

## See also

- [change_dataitem_time_method](change_dataitem_time_method.md)
- [area_element_group](area_element_group.md)
- [post_point](post_point.md)
