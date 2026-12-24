# Heat: convection and diffusion

The heat equation of Tochnog is the convection-diffusion equation for the
temperature field `T`, with a possible heat source, a heat sink to the
environment and a coupling to the groundwater flow.

## Description

The temperature is a degree of freedom of its own. It is declared in the
initialization part of the input file with `condif_temperature`, and it
is solved on the elements whose group has `-condif` in its `group_type`.
The equation is assembled by the routine `general()` in `general.cc`,
which treats the temperature unknown like every other principal unknown:
the capacity term is lumped (the row sum of the element), the diffusion
term uses the partial integration of Green, and the convection term is
added to the same row.

Besides diffusion and the heat records, the temperature equation includes
convection by the material, the specified flow and the groundwater
velocity. The contact analysis can also add a temperature penalty and
the heat of friction (see [Contact analysis](theory_contact.md)).

## The governing equation

The temperature field satisfies

$$
\rho c \frac{\partial T}{\partial t} + \rho c\, \boldsymbol{\beta} \cdot \nabla T
= \nabla \cdot ( k \nabla T ) + S - a T
$$

where

| Symbol | Meaning | Record |
|---|---|---|
| $T$ | the temperature, the `temp` degree of freedom | `condif_temperature` |
| $\rho$ | the density of the heat-carrying material | `group_condif_density` |
| $c$ | the specific heat capacity | `group_condif_capacity` |
| $k$ | the thermal conductivity, isotropic or per global direction | `group_condif_conductivity` |
| $\boldsymbol{\beta}$ | the convection velocity of the heat, relative to the mesh | see below |
| $S$ | the heat source per unit volume | `condif_heat_volume`, `force_element_volume` |
| $a$ | the absorption per unit volume, a heat sink | `group_condif_absorption` |

The density defaults to 0. When the `materi_density` degree of freedom
is present, its nodal value is used; the record `group_condif_density`,
when given, overrides it.

The convection velocity $\boldsymbol{\beta}$ is measured relative to the
mesh. It has three contributions:

* the material velocity, added only when `general()` enables convection
  through `options_convection -yes` or `control_options_convection -yes`
  (the default is `-no`) and the row is not Lagrangian (not a
  `materi_displacement` analysis and not `options_mesh
  -follow_material` in that direction); `node_convection_apply -no`
  suppresses this contribution at that node;
* the flow velocity of `group_condif_flow` and, when the model has the
  `groundflow_velocity` dof, the groundwater velocity `gvel`; both are
  added independently of `options_convection`, but are omitted when the
  row follows the material (`materi_displacement` or `options_mesh
  -follow_material`);
* the node remesh velocity, which is always subtracted.

The terms are assembled as follows.

* The capacity term $\rho c\, \partial T / \partial t$ is the lumped
  inertia of the temperature unknown in `general()`: the row sum of the
  element times $\rho c$ divided by the time step. It is only present
  when the inertia is switched on with `options_inertia -yes`; with the
  default (`options_inertia` absent, or `-no`) the equation is the
  steady one and the capacity term is missing.
* The diffusion term $\nabla \cdot (k \nabla T)$ is assembled with the
  partial integration of Green: the element matrix holds
  $\int k \, \nabla N_i \cdot \nabla N_j \, dV$ and the right-hand side
  holds $-\int k \, \nabla N_i \cdot \nabla T \, dV$, so the natural
  boundary condition is the zero heat flux.
* The convection term $\rho c\, \boldsymbol{\beta} \cdot \nabla T$ is
  assembled together with its (stabilizing) contribution to the matrix.
  When the velocity is large compared to the diffusion, the program adds
  an artificial diffusion, computed from the local Peclet number, so
  that the equation stays solvable. The artificial diffusion is
  switched off with `options_stabilization -no`.
* The absorption term $-a T$ is assembled in `condif.cc` in the routine
  `condif()`: it is lumped on the diagonal, like the capacity term, and
  it has no source counterpart. It is therefore a sink that removes heat
  proportionally to the temperature, with a zero temperature as the
  environment.
* The heat source $S$ has two input forms. In `condif()` the record
  `condif_heat_volume` gives its value, `condif_heat_volume_time` and
  `condif_heat_volume_sine` its time dependence and
  `condif_heat_volume_factor` its spatial distribution. Separately,
  `force_element_volume_set()` in `force.cc` evaluates
  `force_element_volume`, and `elem()` in `elem.cc` adds its values to
  every principal unknown. The temperature component therefore acts as
  a heat source, while the velocity components are material body forces.

## Heat exchange with the environment

Two boundary conditions describe the exchange with the environment. Both
are integrated over the edges of the elements, in the routine `area()`
in `area.cc`, and both are given per unit surface.

Convection to the environment:

$$
q_c = \alpha \, ( T_{env} - T )
$$

Radiation to the environment:

$$
q_r = \alpha_r \, ( T_{env}^4 - T^4 )
$$

The radiation flux is not linear in the temperature, so the program
linearizes it around the temperature of the last iteration: the
stiffness contribution is $4 \alpha_r T^3$ and the load contribution is
$\alpha_r (T_{env}^4 - T^4)$. The convection flux is linear already: the
stiffness contribution is $\alpha$ and the load contribution is
$\alpha T_{env}$.

The records are `condif_convection` and `condif_radiation`, with the
value layout `alpha T_env`; the edge they act on is selected with
`condif_convection_geometry` and `condif_radiation_geometry`, or with
the element, element group, side and node restrictions of the
`_edge_normal` families (`condif_convection_edge_normal`,
`condif_radiation_edge_normal`). The edge normal of the element is the
direction of the flux, so a convection on an interior edge does not
cancel: it acts from both sides.

A prescribed heat flux normal to an edge is given with
`condif_heat_edge_normal`, with the value layout `heat`; it is
distributed over the nodes of the edge as an equivalent nodal heat. The
time dependence of that flux is set with `condif_heat_edge_normal_time`
or `condif_heat_edge_normal_sine`.

## Degrees of freedom

The declaration `condif_temperature` in the initialization part adds one
scalar degree of freedom to every node, the `temp` dof. It is a
principal unknown: it is solved for, and it is the unknown that the
temperature-dependent material models read.

The declaration `derivatives` adds the derivatives of the temperature
to the node record: `xtemp`, `ytemp`, `ztemp` and `ttemp`. They are
filled by the program and are meant for the output, not for the input.

## Boundary conditions

| Condition | How it is given |
|---|---|
| A prescribed temperature | `bounda_unknown` with the dof `-temp`, with the time history in `bounda_time` |
| Convection to the environment | `condif_convection` with `condif_convection_geometry` |
| Radiation to the environment | `condif_radiation` with `condif_radiation_geometry` |
| A prescribed heat flux | `condif_heat_edge_normal` with `condif_heat_edge_normal_geometry` |
| An insulated edge | nothing: the zero flux is the natural condition of the element |
| A heat source in the volume | `condif_heat_volume` |

## Example

A slab of one unit length and one unit height conducts heat from a
prescribed temperature of 1 at the left edge to an environment of
temperature 0 at the right edge. The conductivity, the capacity and the
density are 1, so the steady solution is linear and the temperature at
the right edge is 0.5: the heat that enters at the left edge leaves
through the right edge, where the convection coefficient is also 1.

```tochnog
echo -no
number_of_space_dimensions 2
condif_temperature
end_initia

bounda_time  0  0 1 100 1
bounda_unknown  0  -ra 1 6 -ra -temp
condif_convection  0  1 0
condif_convection_geometry  0  -geometry_line 1
control_timestep  0  1 1
element  1  -quad4 1 2 6 7
element  2  -quad4 2 3 7 8
element  3  -quad4 3 4 8 9
element  4  -quad4 4 5 9 10
geometry_line  1  1 0 1 1 1e-05
group_condif_capacity  0  1
group_condif_conductivity  0  1
group_condif_density  0  1
group_type  0  -condif
node  1  0 0
node  2  0.25 0
node  3  0.5 0
node  4  0.75 0
node  5  1 0
node  6  0 1
node  7  0.25 1
node  8  0.5 1
node  9  0.75 1
node  10  1 1
options_inertia   -no
options_processors   1
options_stabilization   -static
print_filter  0  -node_dof -all -temp
end_data
```

The run writes the temperature of every node: 1 at the left edge and
0.5 at the right edge, with a linear profile in between.

![Temperature along the slab at the steady state](fig/theory_field_heat.svg)

## Sources

* Dennis Roddeman, *Tochnog User's Manual*, version 3.0 (2014), chapter
  3 "Equations", sections 3.1 "Convection and diffusion of heat",
  3.1.1 "Convection-diffusion equation", 3.1.2 "Convection to
  environment" and 3.1.3 "Radiation to environment". The GNU manual
  gives the notation used above and the meaning of the records; the
  equations themselves are checked against the routines `general()`,
  `condif()` and `area()` of this program.

## Differences with the Professional version

* The conductivity of a group is read per space direction in this
  program, so `group_condif_conductivity` with several values gives a
  diagonal conductivity in the global axes. The Professional reads the
  first value only. The difference is recorded as `C29` in
  [DIVERGENCES-PROFESSIONAL](../../DIVERGENCES-PROFESSIONAL.md).
* The lumped capacity and the lumped absorption of the `tria6` element
  use the HRZ weights of the element instead of the row sum of the
  quadrature rule. The difference is recorded as `TRIA6-HRZ` in
  [DIVERGENCES-PROFESSIONAL](../../DIVERGENCES-PROFESSIONAL.md).
* The Professional has no `condif_absorption` record of its own; the
  absorption of this program has no counterpart there.

## See also

* [group_condif_conductivity](../group_condif_conductivity.md)
* [condif_heat_volume](../condif_heat_volume.md)
* [condif_heat_edge_normal](../condif_heat_edge_normal.md)
* [condif_convection_edge_normal](../condif_convection_edge_normal.md)
* [condif_radiation_edge_normal](../condif_radiation_edge_normal.md)
* [Groundwater flow](theory_groundflow.md)
* [Contact analysis](theory_contact.md)

## History

* This chapter is part of Part I of the user manual.
