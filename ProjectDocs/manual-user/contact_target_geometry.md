# contact_target_geometry

Defines a contact target by a geometry entity: contacting nodes may not enter that geometry.

**Status:** complete

## Description

`contact_target_geometry` gives the geometry that encloses a contact target. A node that penetrates the target is pushed back along the outward normal of the geometry by the contact penalty, with the friction of the contact acting along the surface. Several targets may be defined on different indices.

`contact_target_geometry` and `contact_target_geometry_switch` are the Professional names of the records that this program knows as `contact_geometry` and `contact_geometry_switch`; both spellings are accepted and mean the same. The records are read in `contact_geometry_get()` and applied in `parallel_contact()` in `contact.cc`; their definitions are `CONTACT_TARGET_GEOMETRY` and `CONTACT_TARGET_GEOMETRY_SWITCH` in `db_records.cc`. The other target type, by element groups, is [contact_target_element_group](contact_target_element_group.md).

## Syntax

```
contact_target_geometry        <index> <geometry_entity> <geometry_index>
contact_target_geometry_switch <index> <switch>
```

The switch record belongs to the geometry record of the same index and can only be used together with it. The program scans the target indices from 0 up to the highest given. If `contact_geometry` and `contact_target_geometry` are both given for the same index, the geometry record and the switch of the name `contact_geometry` are used.

## Parameters

| Parameter | Meaning |
|---|---|
| `index` | Index of the target geometry. |
| `geometry_entity` | Keyword of the geometry entity, for example `-geometry_point` or `-geometry_line`. |
| `geometry_index` | Index of that geometry entity. |
| `switch` | `-yes` or `-no` (default `-no`). `-yes` reverses the outward normal of the geometry of the same index, so the other side of the geometry counts as the target. |

## Example

One `-bar2` element along x. Node 1 is at 0 and node 2 starts at 0.99 with the initial velocity 0.03 towards a `geometry_point` at x = 1.3 with tolerance 0.3, which is a ball whose left boundary lies at x = 1. The contact penalty holds node 2 at x = 1.

```tochnog
echo -no
number_of_space_dimensions 1
materi_velocity
materi_stress
end_initia
mesh -follow_material
node 1  0.
node 2  0.99
element 1  -bar2  1 2
group_type 0  -materi
group_materi_density 0  1.
geometry_point 1  1.3 0.3
node_dof 2  0.03  0. 0. 0. 0. 0. 0.
contact_penalty_velocity  10.
contact_target_geometry 1  -geometry_point 1
timestep_predict_velocity -yes
control_timestep  10  1. 1.
target_item  1  -node 2 0
target_value 1  1.0 1.e-3
end_data
```

Look at node 2 in the `.dbs` file: it ends at x = 1, and its velocity is still 0.01 at the end of the step.

```
node  2  1
node_dof  2  0.01 0 0 0 0 0 0
```

With `contact_target_geometry_switch 1 -yes` on the same target the normal is reversed, node 2 is on the target side and flies freely to x = 1.02.

## Output

The geometry record and the switch are written to the `.dbs` file as given.

## Notes

- The contact works on the velocity unknowns. The model needs `materi_velocity` and the normal penalty `contact_penalty_velocity`; without `contact_penalty_velocity` the normal force is zero. `contact_friction` or `contact_plasti_friction` add friction.
- The normal force is `contact_penalty_velocity` times the penetration, directed along the outward normal; `contact_relaxation` scales the penalty term and `contact_stick` selects stick or slip.
- The position that is tested against the geometry is the node position plus its displacement when `materi_displacement` is initialized, plus the velocity times the time step in the first equilibrium iteration and in every iteration along a direction of a `-fixed_in_space` mesh without `materi_displacement`.
- The geometry can be any geometry entity. For a `geometry_point` the tolerance in the record is the radius of the ball; for a `geometry_line` in 2D the normal is perpendicular to the line and its sign follows the order in which the two end points are given.
- Contact is enabled by the presence of contact data, and can be switched off with [contact_apply](contact_apply.md) or `control_contact_apply`. If neither a target geometry nor a target element group is given, every element acts as a target (see [contact_target_element_group](contact_target_element_group.md), row `CONTACT-TARGET-REQUIRED`).
- The input check in `check.cc` that requires `materi_velocity` is bound to the record names `contact_geometry` and `contact_geometry_switch`; the names `contact_target_geometry` and `contact_target_geometry_switch` are not in that check, but the calculation needs `materi_velocity` in the same way.

## Differences with the Professional version

- With contact, `inertia_apply -yes` and `solver -diagonal` the Professional crashes on the first step; this program runs (row `CONTACT-INERTIA-DIAGONAL-CRASH` in [DIVERGENCES-PROFESSIONAL.md](../DIVERGENCES-PROFESSIONAL.md)).
- For a `geometry_line` in 2D this program takes the normal of the manual, perpendicular to the line and oriented by the order of its two end points, so reversing the points flips the normal. The Professional ignores that order and finds no contact for a vertical line with nodes on either side unless the switch is set (row `C172-GEOMETRY-LINE-NORMAL`).

## See also

- [contact_target_element_group](contact_target_element_group.md)
- [contact_apply](contact_apply.md)
- [contact_heat_generation](contact_heat_generation.md)
- [geometry_options_2026](geometry_options_2026.md)
- [inertia_apply](inertia_apply.md)
