# slide_axisymmetric

Multiplies the forces of a slide geometry by the circumference of the ring, so that a slide model becomes axisymmetric.

**Status:** complete

## Description

In an axisymmetric model the plane mesh stands for a ring around the axis of symmetry. A wall of a `slide_geometry` is then a ring too, and the force that the wall carries is not the force of one section but the force of the whole ring. With `slide_axisymmetric -yes` every slide force is multiplied by the circumference `2*pi*r`, where `r` is the radial distance of the node to the axis: the x coordinate of the node.

In the rigid-wall law, a `slide_geometry` without `slide_stiffness` and without `slide_damping`, the circumference is applied to the friction force of `slide_friction`. In the spring law, a slide geometry with `slide_stiffness` or `slide_damping`, it is applied to every force, every spring stiffness and every damper of the slide.

## Syntax

```
slide_axisymmetric 0 -yes
```

A switch with one value. The program reads the record at index 0 only, in `slide_spring()` and `slide_penalty_law()` in `slide.cc`; a record with another index has no effect.

## Parameters

| Parameter | Meaning |
|---|---|
| `0` | Index of the record. Only index 0 is read. |
| `-yes` | Multiply the slide forces by `2*pi*r`. |
| `-no` | No ring factor. This is the default when the record is absent. |

## Example

An axisymmetric block of one `-quad4` element of height 1 between radius 1 and radius 2, with the bottom edge on a slide geometry and a normal spring of 1000. The two nodes of the bottom edge lie at different radii:

```tochnog
echo -no
number_of_space_dimensions 2
materi_velocity
materi_velocity_integrated
materi_stress
end_initia
node 1  1 0
node 2  2 0
node 3  1 1
node 4  2 1
element 1  -quad4 1 2 3 4
group_type 0  -materi
group_materi_elasti_young 0  100.
group_materi_elasti_poisson 0  0.
group_materi_memory 0  -updated_without_rotation
group_materi_density 0  1.
group_axisymmetric 0  -yes
geometry_line 1  1. 0. 2. 0. 1.e-4
slide_geometry 10  -geometry_line 1
slide_stiffness 10  1000. 1000.
slide_axisymmetric 0  -yes
bounda_dof 0  3 -vely
bounda_dof 1  4 -vely
bounda_time 0  0. -1.e-2 10. -1.e-2
bounda_time 1  0. -1.e-2 10. -1.e-2
control_timestep 0  0.1 0.1
end_data
```

In the database, `node_slide_force 1` has -0.394649 and `node_slide_force 2` has -0.500658. Both are the normal spring force `k_n * u_n` times the ring factor: at node 1 the ring is `2*pi*1` and at node 2 it is `2*pi*2`.

## Output

The ring factor scales the forces that the slide law applies and its output records: `node_slide_force`, and `node_slide_direction` and `node_slide_f` of the spring law. See [slide_geometry](slide_geometry.md).

## Notes

- In the spring law the ring factor is also switched on by `group_axisymmetric -yes` of an element group, when `slide_axisymmetric` is absent or `-no`. The rigid-wall law takes the factor from `slide_axisymmetric` only.
- The radius is the x coordinate of the node in the current coordinates (`node`).
- The model needs `materi_velocity`; the slide records are checked in `check.cc`.

## Differences with the Professional version

No known differences.

## See also

- [slide_geometry](slide_geometry.md)
- [slide_damping](slide_damping.md)
- [slide_plasti_friction](slide_plasti_friction.md)

## History

Verified on the corpus input `slide_axi`: an axisymmetric `-quad4` block with slide friction and a normal spring.
