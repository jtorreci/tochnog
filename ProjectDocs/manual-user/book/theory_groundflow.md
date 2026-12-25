# Groundwater flow

The groundwater flow of Tochnog is the storage equation for the
hydraulic head of a saturated or partly saturated porous medium, with an
optional coupling to the deformation of the skeleton.

## Description

The groundwater flow is a field of its own. It is declared in the
initialization part of the input file with `groundflow_pressure` (the
hydraulic head) and, optionally, with `groundflow_velocity` (the Darcy
velocity), `groundflow_saturation` (the degree of saturation) and
`groundflow_pressure_gradient` (the gradient of the head). It is solved
on the elements whose group has `-groundflow` in its `group_type`.

The equation is assembled by the routine `general()` in `general.cc`,
which reads the permeability and the capacity of the group, and by the
routine `groundflow()` in `groundfl.cc`, which adds the coupling with
the deformation of the material and the recovery of the saturation. The
permeability, the capacity and the unsaturated law are read by the
routine `groundflow_data()` in `groundda.cc`.

## The governing equation

The hydraulic head $h$ satisfies the storage equation

$$
C \frac{\partial h}{\partial t} + C\, \boldsymbol{\beta} \cdot \nabla h
= \nabla \cdot ( \boldsymbol{k} \nabla h ) + \nabla \cdot \boldsymbol{u}
$$

where

| Symbol | Meaning | Record |
|---|---|---|
| $h$ | the hydraulic head, the `pres` degree of freedom | `groundflow_pressure` |
| $C$ | the storage capacity of the porous medium | `group_groundflow_capacity` |
| $\boldsymbol{k}$ | the permeability, one value per space direction | `group_groundflow_permeability` |
| $\boldsymbol{\beta}$ | the convection velocity of the head, relative to the mesh | `materi_velocity`, `options_convection` |
| $\boldsymbol{v}$ | the Darcy velocity, recovered from the head in the `gvel` degree of freedom | `groundflow_velocity` |
| $\boldsymbol{u}$ | the velocity of the material (the skeleton) | `materi_velocity` |
| $\rho_w$ | the density of the water | `groundflow_density` |
| $z$ | the last global coordinate | the node coordinates |

The convection velocity of the head is measured relative to the mesh: it
is the material velocity (only when convection is enabled and the row is
not Lagrangian) minus the node remesh velocity. The Darcy velocity
$\boldsymbol{v}$ is not part of it; it enters only the heat convection
of [Heat: convection and diffusion](theory_heat.md). The term
$\nabla \cdot \boldsymbol{u}$ is the coupling with the deformation: it
is the rate at which the volume of the porous medium changes, and it is
only present when the consolidation coupling is switched on (see below).

The terms are assembled as follows.

* The capacity term $C\, \partial h / \partial t$ is the lumped inertia
  of the head unknown in `general()`. Like every principal inertia it is
  only present when `options_inertia -yes` is given; with the default
  the equation is the steady one.
* The diffusion term $\nabla \cdot (\boldsymbol{k} \nabla h)$ is
  assembled with the partial integration of Green, so the natural
  boundary condition is the zero flux.
* The Darcy velocity follows from the permeability and the gradient of
  the head,

  $$
  v_i = k_i \frac{\partial h}{\partial x_i}
  $$

  which is the sign convention of this program and of the Professional
  version. The velocity is not an independent unknown: `groundflow()` in
  `groundfl.cc` recovers it from the current (new) gradient of the head
  in the row of the `gvel` degree of freedom, not from the previous time
  step. The GNU manual of 2014 gives the opposite sign; see the
  differences below.
* The coupling term $\nabla \cdot \boldsymbol{u}$ is assembled in
  `groundfl.cc` in the routine `groundflow()`. It is the divergence of
  the material velocity, taken from the `materi_velocity` degree of
  freedom, and it couples the head row to the velocity rows of the
  element matrix. It is only present when the coupling is switched on
  with `groundflow_consolidation_apply -yes` or with
  `control_groundflow_consolidation_apply -yes` for the time steps of
  one control index. The record
  `group_groundflow_consolidation_apply` can only exclude the elements
  of a group from a coupling that is active elsewhere; it cannot
  activate one. The default is off, so a groundwater flow model without
  that record is not a consolidation analysis.

## The total pressure, the phreatic level and the unsaturated zone

The degree of freedom of the head is not a pressure. The total pore
pressure of the medium follows from the head and the gravity:

$$
p_{total} = h - \rho_w g_z z
$$

where $z$ is the last global coordinate and $g_z$ the corresponding
component of the gravity (negative when the gravity points downwards).
The routine `groundflow_phreatic_coord()` in `groundfl.cc` evaluates the
total pressure and the static pressure at a node; it returns no dynamic
pressure.

The phreatic level is the height of the free water surface. It is given
by the record `groundflow_phreatic_level`, which holds one height or a
table of heights (the pairs $x, z$ of a line in two dimensions), and by
`groundflow_phreatic_level_multiple`, which holds several levels, each
with its own domain of elements, groups or nodes. The level gives the
static pore pressure

$$
p_{static} = \rho_w g_z ( z_L - z )
$$

and, at the nodes on or above the level, the free-surface condition: the
head of such a node is $h = \rho_w g_z z_L$. At the level itself the
raw total pressure is zero; above it, the default total-pressure limit
sets the total pressure to zero. For the single-level record the
free-surface condition can be switched off with
`groundflow_phreaticlevel_bounda -no`; multiple levels that are not
`_static -yes` always receive it.

The routine `groundflow_phreatic_coord()` caps the static pressure by
`groundflow_pressure_atmospheric` (default 0) and the total pressure by
`groundflow_total_pressure_limit` (default 0), then adds
`groundflow_addtopressure` when that record is present. With the
default total limit of 0 the total pressure is zero above the level and
the medium is dry there.

Above the water table the medium can be unsaturated. The unsaturated law
is the van Genuchten law, given by the record
`group_groundflow_nonsaturated_vangenuchten` with the parameters
$S_{res}$, $S_{sat}$, $\alpha$, $\ell$ and $n$. For suction ($p > 0$)
the saturation is

$$
S(p) = S_{res} + (S_{sat} - S_{res}) \left[ 1 + \left( \frac{\alpha p}{\rho_w \sum_i |g_i|} \right)^n \right]^{(1-n)/n}
$$

with the relative permeability

$$
k_{rel} = S_e^{\ell} \left[ 1 - \left( 1 - S_e^{n/(n-1)} \right)^{(n-1)/n} \right]^2,
\qquad S_e = \frac{S - S_{res}}{S_{sat} - S_{res}}
$$

where $p$ is the total pore pressure at the integration point and
$k_{rel}$ is floored at $\varepsilon$, the record
`group_groundflow_nonsaturated_eps_permeability` (default $10^{-4}$).
For $p \le 0$ the point is saturated: $S = S_{sat}$, the relative
permeability is not reduced and no capacity desaturation term is added.

The law is evaluated only when $\rho_w \sum_i |g_i| > 0$. With the group
record `group_groundflow_nonsaturated_vangenuchten` present the law
defaults to on; `groundflow_nonsaturated_apply -no` or
`control_groundflow_nonsaturated_apply -no` disables it. The porosity
`group_groundflow_porosity` is optional and defaults to 0. The
unsaturated permeability is the saturated one times $k_{rel}$, and the
capacity gets the signed term `por` times $dS / d\phi_p$, where `por`
is the porosity and $\phi_p = -p / (\rho_w \sum_i |g_i|)$ is the
pore-pressure head.

## The coupling with the deformation

The pore pressure acts on the skeleton of the porous medium. In
`materi.cc` the total pressure of the node is added to the diagonal of
the total stress of the elements whose group has `-groundflow` in its
`group_type`; the stress that the constitutive model computes is
therefore the effective stress, the stress of the skeleton. The factor
`groundflow_pressure_factor` scales the pore pressure.

Three further couplings exist.

* The wet and the dry density of the soil: the record
  `group_materi_density_groundflow` gives a pair of densities, and the
  program chooses the wet one below the phreatic level and the dry one
  above it.
* The mechanics-only static pore pressure: with
  `groundflow_phreatic_level_static -yes` and a group with `-groundflow`
  in its `group_type`, but without the `groundflow_pressure` unknown,
  the static pore pressure of the level is a prescribed load on the
  skeleton. No flow equation is solved then.
* The pore pressure in a tension crack: with
  `group_groundflow_total_pressure_tension` (the plastic-tension
  threshold and a water height), when the largest principal
  plastic-tension strain exceeds the threshold, the static water
  pressure replaces the flow pore pressure if its absolute value is
  larger.

## Degrees of freedom

| Declaration | Degree of freedom | Meaning |
|---|---|---|
| `groundflow_pressure` | `pres` | the hydraulic head; a principal unknown |
| `groundflow_velocity` | `gvelx`, `gvely`, `gvelz` | the Darcy velocity, recovered from the current head gradient |
| `groundflow_saturation` | `gsat` | the degree of saturation, recovered from the integration points |
| `groundflow_pressure_gradient` | `pres_gradx`, `pres_grady`, `pres_gradz` | the gradient of the head |

## Boundary conditions

| Condition | How it is given |
|---|---|
| A prescribed head | `bounda_unknown` with the dof `-pres`, with the time history in `bounda_time` |
| A prescribed total pressure | `bounda_unknown` with the dof `-topres`; the program converts it into a head |
| The water column of a boundary | `bounda_water -yes` with `groundflow_phreatic_level` |
| A prescribed flux | `groundflow_flux_edge_normal` with `groundflow_flux_edge_normal_geometry` |
| A seepage face | `groundflow_seepage_node` or `groundflow_seepage_geometry` with `groundflow_seepage_eps` |
| The free surface at the phreatic level | nothing: the program prescribes the head of the nodes on or above the level (switch off the single level with `groundflow_phreaticlevel_bounda -no`; multiple non-static levels always receive it) |
| An impermeable edge | nothing: the zero flux is the natural condition of the element |

## Example

A horizontal strip of soil receives a hydraulic head of -1 at its left
edge. The head is 0 everywhere at the start of the analysis, so the
water flows into the strip and the head diffuses into it. The
permeability and the capacity are 1, so the diffusion length of the
head is $\sqrt{k t / C} = 0.5$ at the end of the analysis, and the head
profile follows the error-function solution of the diffusion equation
on the half line. The gravity is not used in this model, so the head is
a potential and not a level.

```tochnog
echo -no
number_of_space_dimensions 2
groundflow_pressure
groundflow_velocity
end_initia

bounda_time  0  0 -1 100 -1
bounda_unknown  0  -ra 1 2 -ra -pres
control_timestep  0  0.001 0.25
element  1  -quad4 1 2 3 4
element  2  -quad4 3 4 5 6
element  3  -quad4 5 6 7 8
element  4  -quad4 7 8 9 10
element  5  -quad4 9 10 11 12
element  6  -quad4 11 12 13 14
element  7  -quad4 13 14 15 16
element  8  -quad4 15 16 17 18
element  9  -quad4 17 18 19 20
element  10  -quad4 19 20 21 22
element  11  -quad4 21 22 23 24
element  12  -quad4 23 24 25 26
element  13  -quad4 25 26 27 28
element  14  -quad4 27 28 29 30
element  15  -quad4 29 30 31 32
element  16  -quad4 31 32 33 34
element  17  -quad4 33 34 35 36
element  18  -quad4 35 36 37 38
element  19  -quad4 37 38 39 40
element  20  -quad4 39 40 41 42
group_groundflow_capacity  0  1
group_groundflow_permeability  0  1
group_type  0  -groundflow
node  1  0 0
node  2  0 0.2
node  3  0.15 0
node  4  0.15 0.2
node  5  0.3 0
node  6  0.3 0.2
node  7  0.45 0
node  8  0.45 0.2
node  9  0.6 0
node  10  0.6 0.2
node  11  0.75 0
node  12  0.75 0.2
node  13  0.9 0
node  14  0.9 0.2
node  15  1.05 0
node  16  1.05 0.2
node  17  1.2 0
node  18  1.2 0.2
node  19  1.35 0
node  20  1.35 0.2
node  21  1.5 0
node  22  1.5 0.2
node  23  1.65 0
node  24  1.65 0.2
node  25  1.8 0
node  26  1.8 0.2
node  27  1.95 0
node  28  1.95 0.2
node  29  2.1 0
node  30  2.1 0.2
node  31  2.25 0
node  32  2.25 0.2
node  33  2.4 0
node  34  2.4 0.2
node  35  2.55 0
node  36  2.55 0.2
node  37  2.7 0
node  38  2.7 0.2
node  39  2.85 0
node  40  2.85 0.2
node  41  3 0
node  42  3 0.2
options_inertia   -yes
options_processors   1
options_stabilization   -static
print_filter  0  -node_dof -all -pres
end_data
```

The run writes the head of every node. The computed profile follows the
error-function solution of the diffusion equation to within a few
percent.

![Hydraulic head in the strip after the diffusion of the imposed head](fig/theory_field_groundflow.svg)

## Sources

* Dennis Roddeman, *Tochnog User's Manual*, version 3.0 (2014), chapter
  3 "Equations", section 3.4 "Ground water flow" and its subsection
  3.4.1 "Storage equation", with the sections on the groundflow
  velocities, the total groundwater pressure, the static and the dynamic
  groundwater pressure, and the boundary conditions of the phreatic
  level. The equations are checked against the routines `general()`,
  `groundflow()`, `groundflow_data()` and `groundflow_phreatic_coord()`
  of this program.

## Differences with the Professional version

* The sign of the Darcy velocity follows the Professional version:
  $v_i = k_i \partial h / \partial x_i$. The GNU manual of 2014 gives
  the opposite sign, which was in the program until the sources of
  2013 were corrected. The sign is described in
  [groundflow_velocity_sign](../groundflow_velocity_sign.md).
* The consolidation coupling is off by default, like in the Professional
  version. The GNU used to couple every model with a material and a
  groundwater group.
* The dry rule of the manual of 2014, which switched the consolidation
  term off where the total pressure and the head are both zero, is not
  applied. The difference is recorded as `DRY-RULE` in
  [DIVERGENCES-PROFESSIONAL](../../DIVERGENCES-PROFESSIONAL.md).
* The static pore pressure of `groundflow_phreatic_level_static` always
  acts on the skeleton. The Professional applies it only when the total
  pressure is post-processed. The difference is recorded as `C10` in
  [DIVERGENCES-PROFESSIONAL](../../DIVERGENCES-PROFESSIONAL.md).
* The matrix of a three-dimensional consolidation analysis is not
  symmetrized by `solver_matrix_symmetric -yes`. The difference is
  recorded as `K24` in
  [DIVERGENCES-PROFESSIONAL](../../DIVERGENCES-PROFESSIONAL.md).

## See also

* [group_groundflow_permeability](../group_groundflow_permeability.md)
* [groundflow_phreatic_level](../groundflow_phreatic_level.md)
* [groundflow_phreatic_level_multiple](../groundflow_phreatic_level_multiple.md)
* [groundflow_phreatic_level_static](../groundflow_phreatic_level_static.md)
* [groundflow_total_pressure_limit](../groundflow_total_pressure_limit.md)
* [groundflow_consolidation_apply](../groundflow_consolidation_apply.md)
* [group_groundflow_nonsaturated_vangenuchten](../group_groundflow_nonsaturated_vangenuchten.md)
* [groundflow_flux_edge_normal](../groundflow_flux_edge_normal.md)
* [Heat: convection and diffusion](theory_heat.md)

## History

* This chapter is part of Part I of the user manual.
