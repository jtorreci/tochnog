# Contact analysis

The contact analysis of Tochnog keeps bodies from penetrating each
other. It adds a normal force, a friction force and, with the heat
equation, the heat that the friction generates.

## Description

The contact analysis is not a field equation but a set of forces that
the program adds to the equations of the material. It runs in the
routine `parallel_contact()` in `contact.cc`, once per equilibrium
iteration, after the element matrices have been assembled.

A contact has two sides.

* The *contacter* is a node of the mesh that may touch the other
  body; the program tests every node of the mesh against the target.
  A target element can only be used when the face that the contact is
  on lies on the boundary of the mesh.
* The *target* is either an element of the mesh or a geometry entity
  (a line, a circle, a polygon). The element targets are selected with
  the record `contact_target_element_group`; the geometry targets with
  `contact_geometry` (the name of this program) or
  `contact_target_geometry` (the name of the Professional version),
  with the switch `contact_geometry_switch` or
  `contact_target_geometry_switch`.

A contact is active when the contacter lies inside the target: the
program projects the position of the contacter onto the face of the
target and compares it with the position of the contacter itself. The
difference, projected on the outward normal of the target, is the
penetration.

## The normal force

The normal force follows from the penalty formulation: it is
proportional to the penetration,

$$
F_n = k_v \, | \delta_n |
$$

where $\delta_n$ is the penetration and $k_v$ the penalty factor, the
record `contact_penalty_velocity`. The force acts on the rows of the
velocity degrees of freedom, so it resists the motion that causes the
penetration; the diagonal of those rows gets $k_v \Delta t$ times the
absolute value of the component of the normal, with a factor `fac` of 2
for an element target and 1 for a geometry target. On an element target
face each node receives that diagonal contribution weighted by its
target shape function. The record `contact_relaxation` scales only this
normal diagonal stiffness, not $F_n$.

The same mechanism couples the other fields across the contact. With
`contact_penalty_pressure` the penalty acts on the `pres` hydraulic
head; with `contact_penalty_temperature` it acts on the `temp`
temperature. With an element target the penalty ties the contacter to
the target: the contacter head or temperature is tied to the
shape-function-weighted target value. A geometry target has no target
field: the penalty pulls the contacter head or temperature toward zero,
and the temperature right-hand side also receives the friction heat
described below.

## The friction force

The friction force acts along the slip direction: the direction of the
difference between the velocity of the target and the velocity of the
contacter, with the normal component removed. Its size is the friction
coefficient times the normal force,

$$
F_f = \mu \, F_n
$$

with the friction coefficient $\mu$ given by the record
`contact_friction`. The record `contact_plasti_friction` has the
layout `phi c` (the friction angle and the cohesion); when it is
present it replaces `contact_friction` by a Mohr-Coulomb limit, the sum
of the cohesion $c$ and the normal force times the tangent of the
friction angle $\phi$, floored at zero:

$$
F_f = \max ( c + F_n \tan \phi, \, 0 )
$$

The contact sticks or slips. The contact slips when the force that the
node resists along the slip direction is at least half the friction
limit; otherwise it sticks, and the friction force is the penalty force
$k_v |v_{slip}| \Delta t$ instead of the friction limit. The record
`contact_stick -no` forces the contact to slip.

## The heat of the friction

The friction does work on the contact, and a part of it becomes heat.
This happens only when the contact is in the slip state; in stick the
heat is zero. The heat generation rate per unit time is

$$
Q = \eta \, F_f \, | v_{slip} |
$$

with the factor $\eta$ given by the record `contact_heatgeneration`
(the name of this program) or `contact_heat_generation` (the name of
the Professional version). With a geometry target the whole amount $Q$
is added to the contacter temperature row. With an element target the
contacter receives $+Q/2$ and each node of the target face receives
$-Q/2$ weighted by its target shape function, as the current code
applies it. The heat then diffuses into the material with the
[heat equation](theory_heat.md).

## The contact spring

A contact spring is an element that ties a node to a solid body with a
spring instead of a penalty force. It is the element type
`-contactspring`, and its law is assembled in the routine
`contactspring()` in `conspr.cc`. The reliable form has two nodes, a
spring between two nodes. The current `contactspring()` always
subtracts the coordinates of node 0 from those of node 1, so the
one-node form (a node that touches the solid body) is not reliable;
use the two-node form.

The spring has a normal direction and two tangential directions. The
normal is the record `group_contactspring_direction`; with
`group_contactspring_direction_automatic -yes` it is computed from the
centres of the elements that the two nodes belong to, and
`group_contactspring_direction_automatic_planes` removes the
components that the user does not want.

The elastic force is the stiffness times the increment of the elongation
along those directions, with the normal stiffness
`group_contactspring_stiffness` and the tangential stiffness the second
value of the same record:

$$
F_k = k_k \, \Delta l_k
$$

Two limits apply. When the normal force is larger than the cohesion
`group_contactspring_cohesion`, the spring loses its force and its
stiffness: the contact is broken. When the tangential force is larger
than the friction coefficient times the normal force, the tangential
force is capped at that limit, while the matrix keeps the elastic
tangential stiffness. The friction coefficient is the record
`group_contactspring_friction`. With
`group_contactspring_friction_automatic -yes` it is derived from the
plastic model of the elements of the spring nodes: a Mohr-Coulomb or
Matsuoka-Nakai model gives $(2/3)\tan\phi$ (the boundary reduction
factor is $2/3$), the DIPRISCO variants use a hardcoded friction angle
of 1 degree, and the value falls back to 0.2 when no supported plastic
model is found. The friction is unlimited and the spring never slips
only when automatic friction is off and no explicit
`group_contactspring_friction` record is present.

The ordinary spring element, the element type `-spring1` or
`-spring2`, is a structural spring with the same structure: the force
is `group_spring_stiffness` times the elongation along
`group_spring_direction`, limited by `group_spring_plasti`, or given
by the stiffness diagram `group_spring_stiffness_nonlinear`.

## Degrees of freedom

The contact analysis adds no degree of freedom of its own. It acts on
the degrees of freedom that the model already has:

* the velocity degrees of freedom (`velx`, `vely`, `velz`): the normal
  and the friction force;
* the pressure degree of freedom (`pres`, the hydraulic head), when
  `contact_penalty_pressure` is given;
* the temperature degree of freedom (`temp`), when
  `contact_penalty_temperature` is given and for the heat of the
  friction.

## Records

| Record | Meaning |
|---|---|
| `contact_apply` | switches the contact analysis on and off; the default is on when the model has contact data |
| `control_contact_apply` | the same switch, for the time steps of one control index |
| `contact_geometry`, `contact_target_geometry` | the geometry that is the target of the contact |
| `contact_geometry_switch`, `contact_target_geometry_switch` | the direction of the normal of the target |
| `contact_target_element_group` | the element groups that may act as the target |
| `contact_penalty_velocity` | the penalty factor of the normal force |
| `contact_penalty_pressure`, `contact_penalty_temperature` | the penalty factors of the `pres` head and the `temp` temperature |
| `contact_relaxation` | a factor on the normal diagonal stiffness only, not on $F_n$ |
| `contact_friction` | the friction coefficient $\mu$ of the simple friction limit |
| `contact_plasti_friction` | the friction angle and the cohesion (`phi c`) of the Mohr-Coulomb limit |
| `contact_stick` | allows the contact to stick; `-no` forces slip |
| `contact_heatgeneration`, `contact_heat_generation` | the part of the frictional energy that becomes heat in slip |

## Example

A block of elastic material is pressed against a rigid wall and slides
along it. The wall is a geometry line; the top edge of the block
penetrates it, so the contact algorithm keeps the block out. The
friction force at the contact resists the sliding, and the heat of the
friction raises the temperature of the block at the contact surface.

```tochnog
echo -no
number_of_space_dimensions 2
materi_velocity
materi_velocity_integrated
materi_displacement
materi_strain_total
materi_stress
condif_temperature
end_initia

bounda_time  0  0 0 100 0
bounda_time  1  0 -0.1 100 -0.1
bounda_time  2  0 0.1 100 0.1
bounda_unknown  0  -ra 1 2 3 -ra -velx
bounda_unknown  1  -ra 7 8 9 -ra -vely
bounda_unknown  2  -ra 7 8 9 -ra -velx
contact_apply  -yes
contact_geometry  0  -geometry_line 1
contact_penalty_velocity  1000
contact_friction  0.1
contact_heatgeneration  10
control_timestep  0  0.1 10
element  1  -quad4 1 2 5 4
element  2  -quad4 2 3 6 5
element  3  -quad4 4 5 8 7
element  4  -quad4 5 6 9 8
geometry_line  1  0 1 1 1 0.01
group_condif_capacity  0  1
group_condif_conductivity  0  0.01
group_condif_density  0  1
group_materi_density  0  1
group_materi_elasti_poisson  0  0
group_materi_elasti_young  0  1000
group_materi_memory  0  -total_linear
group_type  0  -materi -condif
node  1  0 0
node  2  0.5 0
node  3  1 0
node  4  0 0.5
node  5  0.5 0.5
node  6  1 0.5
node  7  0 1
node  8  0.5 1
node  9  1 1
options_convection  -no
options_inertia  -yes
options_mesh  -fixed_in_space -fixed_in_space
options_processors  1
options_stabilization   -static
print_filter  0  -node_dof -all -temp
end_data
```

The run writes the temperature of every node. The temperature is
highest at the contact surface, where the heat of the friction is
generated, and it decreases into the block.

![Temperature in the block after the frictional heating](fig/theory_field_contact.svg)

## Sources

* Dennis Roddeman, *Tochnog User's Manual*, version 3.0 (2014), chapter
  3 "Equations", section 3.3 "Contact analysis" with its subsections
  3.3.1 "Penalty formulation" and 3.3.2 "Friction and frictional heat
  generation", which give the normal force, the friction force and the
  heat generation rate. The equations are checked against the routine
  `parallel_contact()` in `contact.cc` and the routine `contactspring()`
  in `conspr.cc`.

## Differences with the Professional version

* The name `contact_geometry` of this program is the name
  `contact_target_geometry` of the Professional version; both names
  are accepted, and the name of this program wins when both are given.
  The same holds for `contact_geometry_switch` and
  `contact_target_geometry_switch`.
* The name `contact_heatgeneration` of this program is the name
  `contact_heat_generation` of the Professional version; both names
  are accepted, and the name of the Professional version wins when
  both are given.

## See also

* [contact_apply](../contact_apply.md)
* [control_contact_apply](../control_contact_apply.md)
* [contact_heat_generation](../contact_heat_generation.md)
* [contact_target_geometry](../contact_target_geometry.md)
* [contact_target_element_group](../contact_target_element_group.md)
* [group_contact_spring_direction_automatic_planes](../group_contact_spring_direction_automatic_planes.md)
* [group_spring_direction](../group_spring_direction.md)
* [Heat: convection and diffusion](theory_heat.md)

## History

* This chapter is part of Part I of the user manual.
