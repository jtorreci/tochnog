# slide_damping

Adds viscous normal and tangential damping to the nodes of a slide geometry.

**Status:** complete

## Description

`slide_damping` puts a damper on every node of the slide geometry with the same index: a normal coefficient `c_n` and a tangential coefficient `c_t`. The damper opposes the velocity of the node,

```
f = -c_n * v_n * n - c_t * v_t
```

with `v` the velocity of the node, `v_n` its component along the normal `n` of the slide geometry and `v_t` its tangential part. It is useful to absorb vibrations of material that slides over a wall, for example an absorbing boundary in a dynamic calculation.

The damping force is part of the slide law of `slide_spring()` in `slide.cc`. A slide geometry with `slide_damping` and no `slide_stiffness` is treated as a slide with springs of zero stiffness: the damper acts alone. The slide forces of the damper appear in `node_slide_force`, with the normal part in the first value and the tangential part in the second.

The record is read in `slide_spring()` in `slide.cc`; its definition is `SLIDE_DAMPING` in `db_records.cc`, two values of class `SLIDE`.

## Syntax

```
slide_damping <index> <c_n> <c_t>
```

The index ties the record to the `slide_geometry` with the same index. The two values are the normal and the tangential damping coefficient.

## Parameters

| Parameter | Meaning |
|---|---|
| `index` | Index of the slide geometry that this damper belongs to. |
| `c_n` | Normal damping coefficient, force per unit normal velocity. |
| `c_t` | Tangential damping coefficient, force per unit tangential velocity. |

Companion records:

| Record | Meaning |
|---|---|
| `control_slide_damping_apply <control index> <switch>` | `-no` switches every `slide_damping` record off in that control index. Default `-yes`. |
| `slide_user <index> <switch>` | `-yes` asks the routine `user_slide_friction_force()` in `user.cc` for the maximum tangential force of the friction cap. Default `-no`. |
| `control_slide_stiffness_apply <control index> <switch>` | `-no` switches the springs off. With no damping left the slide law then returns without acting. |
| `slide_plasti_friction <index> <phi> <c>` | Coulomb cap `c + |F_n| tan(phi)` on the spring force. See [slide_plasti_friction](slide_plasti_friction.md). |

## Example

A unit square with its bottom edge on a slide geometry. The top edge is pressed down and dragged to the right; the bottom edge carries only a damper:

```tochnog
echo -no
number_of_space_dimensions 2
materi_velocity
materi_velocity_integrated
materi_stress
end_initia
node 1  0 0
node 2  1 0
node 3  0 1
node 4  1 1
element 1  -quad4 1 2 3 4
group_type 0  -materi
group_materi_elasti_young 0  1.
geometry_line 1  0. 0. 1. 0. 1.e-4
slide_geometry 10  -geometry_line 1
slide_damping 10  100. 10.
bounda_dof 0  3 -vely
bounda_dof 1  4 -vely
bounda_time 0  0. -1.e-2 100. -1.e-2
bounda_time 1  0. -1.e-2 100. -1.e-2
bounda_dof 2  3 -velx
bounda_dof 3  4 -velx
bounda_time 2  0. 1. 100. 1.
bounda_time 3  0. 1. 100. 1.
control_timestep 0  1.e-2 0.1
end_data
```

`node_slide_force 1` in the database is `0.0244589 -0.0249622`: the first value is `c_n * v_n` = 100 times the normal velocity 2.446e-4 of node 1 and the second is `-c_t * |v_t|` = -10 times the tangential velocity 2.496e-3.

## Output

The damper acts on `node_slide_force`, slot 0 for the normal direction and slot 1 for the tangential direction, together with the spring force when `slide_stiffness` is also present. The other slide records are `node_slide_direction` and `node_slide_f`; see [slide_geometry](slide_geometry.md).

## Notes

- The model needs `materi_velocity`; the slide records are checked in `check.cc`.
- The forces of the damper are added to `node_slide_force` outside the friction cap of `slide_plasti_friction`: the cap limits the spring force only.
- In an axisymmetric model the damper force is multiplied by the ring circumference `2*pi*r`; see [slide_axisymmetric](slide_axisymmetric.md).
- `slide_user -yes` calls `user_slide_friction_force()` with the node, the slide index, the normal spring force and the size of the tangential displacement, and takes back the maximum tangential force; on input that value holds the `slide_plasti_friction` cap. The routine of the distributed source stops the run with `Error: routine user_slide_friction_force is not programmed.`; edit `user.cc` and rebuild to use it.

## Differences with the Professional version

- The GNU damper is a true viscous damper on the node velocity, `-c_n * v_n * n - c_t * v_t`. The Professional computes its damping force as `c * u / dt` with `u` the total slide displacement, which is a spring of stiffness `c/dt` that changes with the time step. The difference is recorded as `SLIDE-DAMPING-VISCOUS` in [DIVERGENCES-PROFESSIONAL.md](../DIVERGENCES-PROFESSIONAL.md). To reproduce a Professional input, add `damping / dt` to `slide_stiffness`.

## See also

- [slide_geometry](slide_geometry.md)
- [slide_axisymmetric](slide_axisymmetric.md)
- [slide_plasti_friction](slide_plasti_friction.md)

## History

The viscous law was chosen over the time-step-dependent spring of the Professional; the choice is recorded in the divergence list of this manual.
