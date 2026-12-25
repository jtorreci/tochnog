# element_interface_intpnt_direction

Writes, for every interface element, the local frame of each integration point and whether the interface is open or closed there.

**Status:** complete

## Description

An interface element works in a local frame: a normal direction `n` perpendicular to the interface, a first tangential direction `t1`, and a second tangential direction `t2`. The interface law turns the relative displacement of the two sides into a normal and a tangential component in that frame, and an anisotropic stiffness applies one stiffness per direction. `element_interface_intpnt_direction` writes the frame of every integration point into the database, so that you can see which direction a stiffness or a stress component refers to.

The companion record `element_interface_intpnt_gap_status` writes the state of every integration point: `-closed` when the accumulated normal strain is at or below the gap of the group, and `-opened` otherwise. It tells you why an interface carries no stress: an interface that is open has neither normal nor tangential stress.

Both records are output records. They are written after every time step, for every element of a group with [group_interface](group_interface.md), and they are not read by the calculation: values given in the input file are overwritten. The writer is `interface_element()` in `interface.cc`; the record definitions are the `ELEMENT_INTERFACE_INTPNT_DIRECTION` and `ELEMENT_INTERFACE_INTPNT_GAP_STATUS` entries of `db_records.cc`, both print records of the `ELEMENT` class.

## Syntax

```
element_interface_intpnt_direction <element> <n_x> <n_y> <n_z> <t1_x> <t1_y> <t1_z> <t2_x> <t2_y> <t2_z> ...
element_interface_intpnt_gap_status <element> -closed -opened ...
```

Both records are indexed by an element number. `element_interface_intpnt_direction` holds nine values per interface integration point: the normal, the first tangential and the second tangential direction, in that order. `element_interface_intpnt_gap_status` holds one status word per integration point.

The number of integration points follows the element type:

| Interface element | Points |
|---|---|
| `-bar2` | 1 |
| `-quad4` | 2 |
| `-quad6` | 3 |
| `-prism6` | 3 |
| `-hex8` | 4 |
| `-hex18` | 9 |
| `-prism12` | 7 |

## Parameters

| Parameter | Meaning |
|---|---|
| `element` | Element number; this is the index of the record. |
| `n_x`, `n_y`, `n_z` | Components of the unit normal of the integration point, pointing from side 1 towards side 2. In 2D the z component is 0. |
| `t1_x`, `t1_y`, `t1_z` | Components of the unit first tangential direction. In 2D the z component is 0. |
| `t2_x`, `t2_y`, `t2_z` | Components of the unit second tangential direction, the cross product of the normal and the first tangential. In 2D this is the z axis with the sign of that cross product. |
| `-closed` | The accumulated normal strain of the point is at or below the gap of its group; the interface carries stress. |
| `-opened` | The accumulated normal strain of the point is above the gap; the interface carries no stress. |

## Example

One interface element along the line through (0, 0) and (0.6, 0.8), held at side 1 and pulled apart at side 2 by 1e-3 in 1 second. The two sides of the element sit on the same points, so the frame follows the first two nodes: the first tangential runs along the side, the normal is its in-plane perpendicular, and the second tangential is the z axis, pointing down. The interface is pulled apart with the default gap of 0, so it is open and carries no stress.

```tochnog
echo -no
number_of_space_dimensions 2
materi_velocity
materi_displacement
materi_stress
end_initia
node 1 0 2
node 2 0.6 2.8
node 3 0 2
node 4 0.6 2.8
element 1 -quad4 1 2 3 4
group_type 0 -materi
group_interface 0 -yes
group_interface_materi_elasti_stiffness 0 1.e3 1.e3
bounda_dof 10 -ra 1 2 -ra -velx -vely
bounda_time 10 0.
bounda_dof 20 -ra 3 4 -ra -vely
bounda_time 20 1.e-3
control_timestep 10 0.1 1.0
end_data
```

The `.dbs` file holds the frame of both integration points and the open state:

```
element_interface_intpnt_direction  1  -0.8 0.6 0 0.6 0.8 0 0 0 -1 -0.8 0.6 0 0.6 0.8 0 0 0 -1
element_interface_intpnt_gap_status  1  -opened -opened
```

## Output

Besides the two records above, the `.dbs` database holds the stress and strain of the interface per integration point (`element_interface_intpnt_stress`, `element_interface_intpnt_strain`), their means over the points ([element_interface_intpnt_stress_average](element_interface_intpnt_stress_average.md), [element_interface_intpnt_strain_average](element_interface_intpnt_strain_average.md)), the accumulated normal strain that the gap rule uses (`element_interface_strain_normal`), and the tension status `element_interface_intpnt_materi_tension_status`, which repeats the `-closed` / `-opened` status of the gap record and also reports an opening by a tension limit.

## Notes

- The normal is oriented from side 1 towards side 2 by `interface_orient_normal()` in `interface.cc`, from the offset of the two sides and from the continuum element attached to each side. An interface that is not attached to any element and whose sides coincide keeps the normal that follows from the node order of side 1: `(-t_y, t_x)` in 2D.
- In 3D the first tangential follows the node order of side 1: along the edge from the first to the second corner of a quadrilateral face, and along the edge from the third corner to the first on a triangular face. The second tangential is always the cross product of the normal and the first tangential.
- [group_interface_tangential_reference_point](group_interface_tangential_reference_point.md) defines the first tangential direction of a 3D interface from a reference point instead of the node order.
- With `group_interface_materi_memory -total_linear` the frame is taken from the geometry at the start of the calculation; with the default `-updated_linear` it follows the current geometry.
- An interface that is opened by a tension limit (`group_interface_materi_plasti_tension_direct`) keeps the status `-closed` in `element_interface_intpnt_gap_status`: the record reports the gap rule only.
- The gap rule is evaluated on the accumulated normal strain without a dilatant opening, and the tolerance of the comparison is 1e-12.

## Differences with the Professional version

- The Professional does not write either record, also not with an opened gap (row `INTERFACE-INTPNT-DIRECTION-GAP` in `DIVERGENCES-PROFESSIONAL.md`). It writes `element_interface_direction` instead, which is not a record of this program, and it reports an opening in `element_interface_intpnt_materi_tension_status`. On straight 2D interfaces the vectors of both programs agree. This program follows the manual and writes both records.

## See also

- [group_interface](group_interface.md)
- [group_interface_tangential_reference_point](group_interface_tangential_reference_point.md)
- [element_interface_intpnt_strain_average](element_interface_intpnt_strain_average.md)
- [element_interface_intpnt_stress_average](element_interface_intpnt_stress_average.md)
