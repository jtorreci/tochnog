# element_contact_spring_direction

Holds the frame of normal and tangential directions that every contact spring element used.

**Status:** complete

## Description

A contact spring element transmits a force from its first node to its second node along a normal direction N, with a tangential stiffness in the two directions T1 and T2 perpendicular to it: the normal carries the normal force (and the cohesion limit), the tangents carry the friction force. After the calculation, `element_contact_spring_direction` holds, for every contact spring element, the three unit vectors the element built and used, as three rows of three components:

| Row | Vector | Meaning |
|---|---|---|
| 1 | N | Normal, from the side of the first node to the side of the second node. |
| 2 | T1 | First tangential direction. |
| 3 | T2 | Second tangential direction. |

The vector components of the contact spring force (`element_contactspring_force`, the GNU name of `element_contact_spring_force` and `element_contact_spring_strain`) are given in this frame: the first is the normal force FN, the second and third are the tangential forces. The record is useful to check the orientation of a spring that carries a wrong sign, and to split a contact spring result into normal and friction parts.

The record is written by `contactspring()` in `conspr.cc`, the routine of the `-contactspring` element, which is also the type of the `-contact_spring` and `-contact_spring2` element names. The GNU name of the record is `element_contactspring_direction`; `element_contact_spring_direction` is accepted as a name of the same record, see [names_2026_aliases](names_2026_aliases.md).

## Syntax

```
element_contact_spring_direction <element> <n_x> <n_y> <n_z> <t1_x> <t1_y> <t1_z> <t2_x> <t2_y> <t2_z>
```

The record is indexed by an element number and holds 9 values: the three components of N, then of T1, then of T2. In 2D the z component of each vector is 0. The record is written by the program; it is not written back to input-format print files.

## Parameters

| Parameter | Meaning |
|---|---|
| `element` | Contact spring element number; the index of the record. |
| `n_x`, `n_y`, `n_z` | Components of the unit normal N, pointing from the side of the first node to the side of the second node. |
| `t1_x`, `t1_y`, `t1_z` | Components of the unit first tangent T1, perpendicular to N. |
| `t2_x`, `t2_y`, `t2_z` | Components of the unit second tangent T2, perpendicular to N and T1. |

## Example

Two `-quad4` blocks, one above the other, joined by two contact springs. The group direction `0 2 0` is given in y; the program normalises it, then turns it to point from the side of the first spring node (the upper block) to the side of the second one (the lower block), so N is (0, -1, 0). The two springs write the same frame.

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
node 3 0 1
node 4 1 1
node 5 0 1
node 6 1 1
node 7 0 2
node 8 1 2
element 1 -quad4 1 2 3 4
element 2 -quad4 5 6 7 8
element 3 -contact_spring2 5 3
element 4 -contact_spring2 6 4
element_group 3 1
element_group 4 1
group_type 0 -materi
group_materi_memory 0 -total_linear
group_materi_elasti_young 0 1.
group_type 1 -contact_spring
group_contact_spring_stiffness 1 1.e6 1.
group_contact_spring_direction 1 0. 2. 0.
bounda_dof 10 -ra 1 2 -ra -velx -vely
bounda_time 10 0. 0. 100. 0.
bounda_force 20 -ra 7 8 -ra -vely
bounda_time 20 1.
control_timestep 0 1. 1.
end_data
```

Look at the `element_contactspring_direction` lines of the `.dbs` file: N is (0, -1, 0), the first tangent is (1, 0, 0) and the second is (0, 0, 1). The lines of the two springs are equal.

```
element_contactspring_direction  3  -0 -1 -0 1 -0 0 -0 0 1
element_contactspring_direction  4  -0 -1 -0 1 -0 0 -0 0 1
```

## Output

- One line per contact spring element in the `.dbs` database, with the 9 components in the order N, T1, T2. The database name of the record is `element_contactspring_direction`; the name `element_contact_spring_direction` resolves to the same record.
- The record is also read back by `contactspring()` as the stored orientation of the spring (see the notes), so a `.dbs` file that contains it keeps the orientation of its springs.
- The force in the same frame is in `element_contactspring_force` (also written by `contactspring()`), the spring force components along N, T1 and T2.

## Notes

### How the normal N is built

`contactspring()` builds N in one of two ways.

**User direction.** With `group_contact_spring_direction` for the group of the spring, the given vector is normalised, so `0 2 0` acts as `0 1 0`. In 2D and 3D it is then turned, when needed, to point from the side of the first node to the side of the second node, so that the normal force FN is positive when the spring extends, whatever sign you gave: `0 0 1` and `0 0 -1` give the same normal. The side of a node is the centroid of the first element of that node that is not a contact spring; a node without such an element counts with its own coordinates.

**Automatic.** Without `group_contact_spring_direction`, or with `group_contact_spring_direction_automatic -yes`, the normal is the side direction itself: the side of the second node minus the side of the first one, normalised. When that vector cannot be normalised the normal is (1, 0, 0); in 1D it is (1, 0, 0) as well. `group_contact_spring_direction_automatic_planes` removes the components whose switch is `-no` and normalises again; when nothing is left the run stops with an input error.

A component beyond the number of space dimensions in a user direction, for example a z component in 2D, is an input error (`Error: please specify a valid direction in GROUP_CONTACTSPRING_DIRECTION.`), as is a zero user direction.

### The tangents T1 and T2

- In 2D, T1 is the normal turned a quarter turn in the plane: `(-n_y, n_x, 0)`.
- In 3D, T1 is `e_z` cross N, normalised. When N lies along z, that cross product is zero and T1 is `e_y` cross N instead, so N (0, 0, 1) gives T1 (1, 0, 0).
- T2 is N cross T1, normalised. N, T1 and T2 form a right-handed orthonormal frame.

### A spring keeps the orientation it had

Once a contact spring has a stored direction with a non-zero normal, `contactspring()` takes the turning of a user direction from that stored normal instead of the side rule. When the elements of a spring node are deleted (excavation), the side rule has no element left and would turn the normal around; the spring keeps its stored orientation. The stored direction is the `element_contactspring_direction` of the element from the previous converged step, or from the input file.

### Record definition

`ELEMENT_CONTACTSPRING_DIRECTION` in `db_records.cc` is a double precision record of the `ELEMENT` class with `MDIM*MDIM` (9) values that is not written to input-format print files. It is allocated in `top.cc` before the time loop when the mesh holds a contact spring. `MDIM` is the largest number of space dimensions (3), so the record always has 9 values, also in 2D.

### Friction

Without `group_contact_spring_friction` or a friction-producing `group_contact_spring_friction_automatic` law, `contactspring()` sets `friction_unlimited`: the slip test is skipped and the tangential response stays elastic. With an active friction law, a spring slips at the tangential force cap f |FN|. Only the force is capped: the system matrix keeps the elastic tangential stiffness, as the Professional. With few equilibrium iterations a slipping spring therefore does not reach the full slip in one step.

## Differences with the Professional version

- Orientation of a user direction: this program turns a `group_contact_spring_direction` so that it points from the side of the first node to the side of the second one, element by element, and a node without a solid element counts with its own coordinates. The Professional gives every spring the same normal, and a node without a solid element counts as a centroid at the coordinate origin, so shifting the mesh changes the orientation (row `C143-CONTACT-SPRING-ORIGIN`). The orientation matters for the cohesion cut-off, which acts on a positive FN.
- Friction with an active friction law and FN = 0: with a normal force of exactly 0 this program limits the tangential force to f FN as well, so the spring slides with no tangential force; the Professional keeps the elastic tangential force there, also with f = 0.5 (row `CONSPR-FRICTION-ZERO-NORMAL`). With any nonzero FN both limit the tangential force to f |FN|. Without a friction law this program does not apply a cap.

## See also

- [group_contact_spring_direction_automatic_planes](group_contact_spring_direction_automatic_planes.md)
- [names_2026_aliases](names_2026_aliases.md)
