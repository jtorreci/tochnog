# The wave equation

The wave equation of Tochnog describes the propagation of a scalar
wave, for example a disturbance of a fluid level or of a temperature
field, with a speed of sound that the element group sets.

## Description

The wave equation is a field of its own. It is declared in the
initialization part of the input file with `wave_scalar` (the scalar
potential) and `wave_fscalar` (its rate in time), and it is solved on
the elements whose group has `-wave` in its `group_type`. The speed of
sound is a property of the element group and is given by the record
`group_wave_speed_of_sound`.

The equation is assembled by the routine `wave()` in `wave.cc`, which
adds the wave operator to the row of the rate, and by the routine
`general()` in `general.cc`, which adds the time derivative of the rate.

## The governing equation

The scalar potential $\phi$ satisfies the wave equation

$$
\frac{\partial^2 \phi}{\partial t^2} = c^2 \nabla^2 \phi
$$

where $c$ is the speed of sound. The program solves it as a set of
first-order equations in time, with the rate $\psi = \partial \phi /
\partial t$ as the unknown that is solved for:

$$
\frac{\partial \psi}{\partial t} = c^2 \nabla^2 \phi,
\qquad
\frac{\partial \phi}{\partial t} = \psi
$$

The first equation is the row of the `fscal` degree of freedom: the
time derivative of the rate is the lumped inertia of `general()` in
`general.cc`, and `wave()` in `wave.cc` assembles the spatial term. The
second equation is not solved as another matrix row. Instead, `dof.cc`
recovers the scalar after the step with the first-order update

$$
\phi_{new} = \phi_{old} + \Delta t \, \psi_{new}.
$$

Consistent with this update, `wave()` puts $\Delta t \, c^2 \int \nabla
N_i \cdot \nabla N_j \, dV$ in the element matrix on the `fscal` row
and column, and $-c^2 \int \nabla N_i \cdot \nabla \phi \, dV$ on the
right-hand side. The matrix is the implicit spatial contribution, not
the scalar Laplacian itself.

The time integration is first order and the mass of the rate is lumped,
so the wave loses amplitude while it travels. A smaller time step keeps
the wave sharper, and more equilibrium iterations per step reduce the
oscillations of the solution.

## Degrees of freedom

| Declaration | Degree of freedom | Meaning |
|---|---|---|
| `wave_scalar` | `scal` | the scalar potential; recovered from the rate, not solved for |
| `wave_fscalar` | `fscal` | the rate of the scalar; the principal unknown that is solved for |

Both declarations are needed: the program refuses a model with only one
of them.

## Records

| Record | Meaning |
|---|---|
| `group_type` with `-wave` | the elements of the group solve the wave equation |
| `group_wave_speed_of_sound` | the speed of sound of the group |
| `options_inertia -yes` | the time derivative of the rate is part of the equation; without it the equation has no time derivative and no wave travels |

## Boundary conditions

| Condition | How it is given |
|---|---|
| A prescribed scalar | `bounda_unknown` with the dof `-scal`; the program then also prescribes the rate of that node as the difference of the scalar over the time step |
| A prescribed rate | `bounda_unknown` with the dof `-fscal` |
| A free end | nothing: the derivative of the scalar normal to the edge is the natural condition of the element |

## Example

A strip of two units length is at rest. At the right edge the scalar is
raised from 0 to 1 between the times 0.05 and 0.1, and lowered back to
0 between 0.1 and 0.15. The disturbance leaves the edge at the speed of
sound, which is 1, and its centre is at about $x = 1.5$, three quarters
of the way along the strip, at the end of the analysis. The wave that
travels is damped by the time integration, so its amplitude is smaller
than the amplitude of the disturbance at the edge.

```tochnog
echo -no
number_of_space_dimensions 2
wave_scalar
wave_fscalar
end_initia

bounda_time  0  0 0 0.05 0 0.1 1 0.15 0 0.6 0
bounda_unknown  0  -ra 41 42 -ra -scal
control_timestep  0  0.05 0.6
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
group_type  0  -wave
group_wave_speed_of_sound  0  1
node  1  0 0
node  2  0 0.2
node  3  0.1 0
node  4  0.1 0.2
node  5  0.2 0
node  6  0.2 0.2
node  7  0.3 0
node  8  0.3 0.2
node  9  0.4 0
node  10  0.4 0.2
node  11  0.5 0
node  12  0.5 0.2
node  13  0.6 0
node  14  0.6 0.2
node  15  0.7 0
node  16  0.7 0.2
node  17  0.8 0
node  18  0.8 0.2
node  19  0.9 0
node  20  0.9 0.2
node  21  1 0
node  22  1 0.2
node  23  1.1 0
node  24  1.1 0.2
node  25  1.2 0
node  26  1.2 0.2
node  27  1.3 0
node  28  1.3 0.2
node  29  1.4 0
node  30  1.4 0.2
node  31  1.5 0
node  32  1.5 0.2
node  33  1.6 0
node  34  1.6 0.2
node  35  1.7 0
node  36  1.7 0.2
node  37  1.8 0
node  38  1.8 0.2
node  39  1.9 0
node  40  1.9 0.2
node  41  2 0
node  42  2 0.2
options_inertia   -yes
options_processors   1
options_stabilization   -static
print_filter  0  -node_dof -all -scal
end_data
```

The run writes the scalar of every node. The disturbance is centred at
about $x = 1.5$, three quarters of the way along the strip, where its
amplitude is about 0.12.

![The wave packet in the strip at the end of the analysis](fig/theory_field_wave.svg)

## Sources

* Dennis Roddeman, *Tochnog User's Manual*, version 3.0 (2014), chapter
  3 "Equations", section 3.5 "Wave equation", which gives the primary
  unknowns `wave_scalar` and `wave_fscalar` and the reason why the
  first time derivative of the scalar is a primary unknown, and example
  11 "Propagation of a disturbance in the wave equation", which shows
  the oscillations of the solution and their reduction with more
  equilibrium iterations per step. The equation is checked against the
  routines `wave()` in `wave.cc` and the time integration of the scalar
  in `dof.cc`.

## Differences with the Professional version

* The wave equation is implemented in this program only. The
  Professional manual has no wave equation, so the records
  `group_wave_speed_of_sound` and the `wave` group type have no
  counterpart there.

## See also

* [Heat: convection and diffusion](theory_heat.md)
* [Groundwater flow](theory_groundflow.md)

## History

* This chapter is part of Part I of the user manual.
