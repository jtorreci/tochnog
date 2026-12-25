# slide_geometry

Marks the nodes on a geometry as slide nodes, where material slides over a wall.

**Status:** complete

## Description

`slide_geometry` is a sliding surface: the nodes on the given geometry may move along the wall but not through it. It is typically used when the place where sliding starts is known beforehand, in particular in an Eulerian calculation where the mesh is fixed in space and the material flows through it, and in calculations with small deformations. Where the sliding plane is not known in advance, use the contact records instead.

What the wall does depends on the records of the same index:

- **Without `slide_stiffness` and without `slide_damping`** the wall is rigid and frictionless. The normal velocity of the slide nodes is held at zero with a penalty, `slide_penalty`, default 1.e15. This is the law of the GNU manual version 3.0: the material follows the wall and slides along it freely, as along a wall of ice or teflon.
- **With `slide_stiffness`** (or with `slide_damping`) the wall is a set of elastic springs between the nodes and the wall: a normal spring `k_n` and a tangential spring `k_t`. The normal spring is two-sided, `F_n = -k_n * u_n` on the node, with `u_n = u . n`; the tangential spring is `F_t = -k_t * u_t` and is capped by the Coulomb law of `slide_plasti_friction` and by the tension limit of `slide_plasti_tension`. A frictionless wall is `slide_stiffness <index> <k_n> 0.`.

The springs act on the total displacement of the node, from the displacement degrees of freedom (`materi_displacement`) or from the integrated velocities (`materi_velocity_integrated`). On a model without either, for example a mesh fixed in space, they act on the slide displacement that the node has accumulated over the steps: `node_slide_displacement` is the value of the previous step plus the node velocity times the time step.

The normal of the slide is the normal of the geometry at the node. The membership of a node is tested with the coordinates of the mesh before deformation, so a node stays on the slide plane where it was created even after it has slid along it. `node_slide <node> <slide_number>` adds a node to a slide even when the node is not on the geometry itself.

## Syntax

```
slide_geometry <index> <geometry_entity> <geometry_entity_index>
```

The record has two values of class `SLIDE` in `db_records.cc` and is read in `slide()` in `slide.cc`.

## Parameters

| Parameter | Meaning |
|---|---|
| `index` | Number of the slide. Every slide record of this surface carries the same index. |
| `geometry_entity` | Geometry keyword that defines the surface, for example `-geometry_line` or `-geometry_point`. |
| `geometry_entity_index` | Index of that geometry record. |

Records of the same index:

| Record | Meaning |
|---|---|
| `slide_stiffness <index> <k_n> <k_t>` | Normal and tangential spring stiffness, force per unit displacement. Switches the surface to the spring law. |
| `slide_damping <index> <c_n> <c_t>` | Viscous normal and tangential damper. See [slide_damping](slide_damping.md). |
| `slide_penalty <index> <value>` | Penalty of the rigid wall of the law without springs. Default 1.e15. |
| `slide_friction <node> <coefficient>` | Friction coefficient of the rigid wall; the record is read at the node number. |
| `slide_plasti_friction <index> <phi> <c>` | Friction angle in radians and cohesion of the spring law. See [slide_plasti_friction](slide_plasti_friction.md). |
| `slide_plasti_tension <index> <sigma_t>` | Maximum tensile force of the connection. Default 1.e300, no limit. |
| `slide_plasti_residual_stiffness <index> <k_nr> <k_tr>` | Fraction of the elastic stiffness kept in the matrix while the node slips. Default 1.e-2. |
| `node_slide <node> <slide index>` | Adds a node to the slide of that index. |

## Example

A unit square of one `-quad4` element. The bottom edge lies on a slide geometry with a normal spring of 1000; the top edge is pushed down:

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
group_materi_elasti_young 0  100.
geometry_line 1  0. 0. 1. 0. 1.e-4
slide_geometry 10  -geometry_line 1
slide_stiffness 10  1000. 0.
bounda_dof 0  3 -vely
bounda_dof 1  4 -vely
bounda_time 0  0. -1.e-2 100. -1.e-2
bounda_time 1  0. -1.e-2 100. -1.e-2
control_timestep 0  1.e-2 0.1
end_data
```

The bottom nodes 1 and 2 are on the wall. `node_slide_force 1` in the database is `-0.047619 0`: the first value is the normal spring force `k_n * u_n` = 1000 times the normal displacement -4.7619e-5 of node 1; the tangential value is zero because `k_t` is zero.

## Output

The spring law writes three records at every slide node, without a declaration in the input:

- `node_slide_direction`: six values, the three components of the unit normal of the slide and the three components of the friction direction on the node.
- `node_slide_f`: the value of the yield function of the friction cap, `|F_t| - (c + |F_n| tan(phi))`; zero when no cap is active.
- `node_slide_force`: the force of the slide in the local frame; the first value is the normal force `k_n * u_n` and the second is minus the magnitude of the tangential force on the node. When the slide has only a damper, the same two values hold the damper force.

On a model without displacement degrees of freedom the spring law also writes `node_slide_displacement`, the accumulated slide displacement of the node.

## Notes

- The model needs `materi_velocity`; the records of the slide family are checked in `check.cc`.
- In the rigid-wall law the normal velocity is penalized with `slide_penalty` and the friction force is `slide_friction` times the normal force. That record is read at the node number, `slide_friction <node> <coefficient>`, unlike the other records of the slide family.
- In an axisymmetric model the slide forces are multiplied by the ring circumference; see [slide_axisymmetric](slide_axisymmetric.md).
- The slide law works on the nodes only: it adds its force to the nodal equations of the slide nodes in every equilibrium iteration and does not integrate along the side.

## Differences with the Professional version

- Without `slide_stiffness` the GNU wall is rigid and frictionless, while the Professional applies no constraint to the nodes of the slide geometry. The difference is recorded as `SLIDE-GEOMETRY-RIGID-WALL` in [DIVERGENCES-PROFESSIONAL.md](../DIVERGENCES-PROFESSIONAL.md).
- `slide_penalty`, `node_slide_displacement` and the reading of `slide_friction` at the node number are properties of the GNU program; they have no row in the divergence list.
- A frictionless wall of the Professional is `slide_stiffness <index> <k_n> 0.`; with that record the two programs agree.

## See also

- [slide_axisymmetric](slide_axisymmetric.md)
- [slide_damping](slide_damping.md)
- [slide_plasti_friction](slide_plasti_friction.md)

## History

The rigid-wall penalty law is the law of the GNU manual version 3.0. The elastic-plastic spring law, the records of the spring family and the accumulated slide displacement on a mesh fixed in space were added afterwards, following the Professional.
