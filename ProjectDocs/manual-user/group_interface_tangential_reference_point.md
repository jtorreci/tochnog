# group_interface_tangential_reference_point

Defines the first tangential direction of a 3D interface group from a reference point in space.

**Status:** complete

## Description

A 3D interface element works in a local frame: a normal `n` that points from side 1 towards side 2, a first tangential direction `t1` and a second tangential direction `t2`. The normal follows from the geometry of side 1, and by default `t1` follows the node order of side 1. `group_interface_tangential_reference_point` gives the element group a point in space and lets the direction from the centre of the element towards that point set `t1` instead.

The frame is built in this order:

1. The normal `n` of side 1 is computed from the geometry as usual; the reference point does not change it.
2. The centre `c` of the element is the mean of all its nodes.
3. The vector from the centre to the reference point is projected onto the plane perpendicular to `n`, and the projection, normalized, is `t1`.
4. `t2` is the cross product of `n` and `t1`.

When the reference point lies on the line through the centre in the direction of the normal, the projection is zero and the default frame from the node order is kept.

Use the record to align the tangential directions with a direction you know: with `kt1` different from `kt2` the elastic stiffness is applied along `t1` and `t2`, the friction law works on the tangential force in the frame, and the records `element_interface_force_tang` and `element_interface_force_tang2` report the two tangential components in that frame. The frame of every integration point is reported in [element_interface_intpnt_direction](element_interface_intpnt_direction.md).

## Syntax

```
group_interface_tangential_reference_point <group> <x> <y> <z>
```

`<group>` is the index, the number of the interface element group. Three coordinates follow the group number.

## Parameters

| Parameter | Meaning |
|---|---|
| `group` | Element group number of the interface group; this is the index of the record. |
| `x`, `y`, `z` | Coordinates of the reference point, in the global system. Any point of the perpendicular plane gives the same `t1`; the distance from the centre does not matter. |

## Example

One `-hex8` interface element in 3D on the square 0..1 by 0..1 in the plane `z = 0`, with side 1 fixed and side 2 slid by 0.001 in the y direction and held in x and z. The normal is the z axis. The reference point `(0.5, 1.5, 5)` is 1 above the centre `(0.5, 0.5, 0)` in y, so its projection makes `t1` the y axis and `t2` the negative x axis. The whole tangential force of the shear appears in `element_interface_force_tang`.

```tochnog
echo -no
number_of_space_dimensions 3
materi_velocity
materi_displacement
materi_stress
end_initia
node 1 0 0 0
node 2 1 0 0
node 3 1 1 0
node 4 0 1 0
node 5 0 0 0
node 6 1 0 0
node 7 1 1 0
node 8 0 1 0
element 1 -hex8 1 2 3 4 5 6 7 8
group_type 0 -materi
group_interface 0 -yes
group_interface_materi_elasti_stiffness 0 1000. 1000. 1000.
group_interface_tangential_reference_point 0 0.5 1.5 5.
bounda_dof 10 -ra 1 2 3 4 -ra -velx -vely -velz
bounda_time 10 0. 0. 100. 0.
bounda_dof 20 -ra 5 6 7 8 -ra -velx -velz
bounda_time 20 0. 0. 100. 0.
bounda_dof 21 -ra 5 6 7 8 -ra -vely
bounda_time 21 0. 0. 1. 1.e-3
control_timestep 10 1. 1.
end_data
```

The first nine values of `element_interface_intpnt_direction` are the normal, `t1` and `t2` of the first point: `0 0 1` (the normal), `0 1 0` (`t1`) and `-1 0 0` (`t2`). All four points carry the same frame, and the tangential forces are:

```
element_interface_intpnt_direction  1  0 0 1 0 1 0 -1 0 0 0 0 1 0 1 0 -1 0 0 0 0 1 0 1 0 -1 0 0 0 0 1 0 1 0 -1 0 0
element_interface_force_tang  1  1 1 1 1
element_interface_force_tang2  1  0 0 0 0
```

Delete the `group_interface_tangential_reference_point` line and the default frame applies: `t1` runs along the first edge of side 1, the x axis, and the same shear gives `element_interface_force_tang2  1  1 1 1 1` with `element_interface_force_tang  1  0 0 0 0`.

## Notes

- The record is read in `interface_element()` in `interface.cc` with `db_get()` and `GET_IF_EXISTS`. The record is defined in `db_records.cc` as `MDIM` double values in the `GROUP_INTERFACE` record class, which is the three coordinates in every dimension.
- The record is used in 3D only. A 2D interface has a single tangential direction, which follows from the normal, and the record is not read.
- The frame is built in `interface_element()` from the coordinates that the memory model of the group selects: the current geometry with `group_interface_materi_memory -updated_linear` and the geometry at the start of the calculation with `-total_linear`.
- The normal still follows from the geometry of side 1 and from the volume elements attached to the two sides, so the reference point cannot turn the normal.
- The perpendicular part of the vector from the centre to the reference point must be longer than 1e-12. A shorter part means that the point lies on the normal line through the centre, and the default frame is kept.
- The projection of the reference point onto the side is what matters; its distance along the normal is irrelevant.
- The default frame is the first edge of side 1 for a quadrilateral face, and the edge from the third to the first corner of side 1 for a triangular face (`-prism6` and `-prism12`).

## Differences with the Professional version

No known differences.

## See also

- [group_interface](group_interface.md)
- [element_interface_intpnt_direction](element_interface_intpnt_direction.md)
- [interface_prism12](interface_prism12.md)
- [hex18](hex18.md)

## History

The record was implemented for 3D interface elements from the description in the manual. The first tangential direction of a `-prism6` and a `-prism12` face was aligned with the Professional on 2026-12-03 (from the third corner of side 1 to the first).
