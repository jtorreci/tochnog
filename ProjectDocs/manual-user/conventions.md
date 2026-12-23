# Conventions

Tochnog records share conventions for indices, values, ranges, switches, degrees of freedom, units, signs and element connectivity.

## Records and indices

A record consists of a keyword followed by its arguments:

```text
<record> <index, when required> <values ...>
```

For example, `bounda_dof 4 ...` and `bounda_time 4 ...` share boundary index
4, while `control_timestep 0 ...` and `control_print_vtk 0 ...` share control
index 0. Indices are integer labels; they need not be consecutive. Reusing an
index for another record of the same family links those records.

A **no-index record** omits that first integer. Examples include `check_nan`,
`input_gmsh` and `post_point_move`, which take only a switch or their listed
values. The syntax section of each feature page shows whether an index is
present. In prose, `no_index` refers to this record-table property, not to a
keyword that should be typed into an input.

## Values and switches

Values can be integers, floating-point numbers, literal strings or option
words. Option words begin with `-`; common switches are `-yes` and `-no`.
Element and degree-of-freedom names also begin with `-`, as in `-quad4` and
`-velx`. Do not substitute `0` or `1` where the documented syntax requires a
switch word.

## Node lists and ranges

Records that accept an index range use an opening `-ra` and a closing `-ra`.
The contents can be an explicit list:

```text
-ra 1 4 7 9 -ra
```

or a generated sequence:

```text
-ra -from 1 -to 9 -step 2 -ra
```

The explicit form above selects exactly 1, 4, 7 and 9; the generated form
selects 1, 3, 5, 7 and 9. `-from` sets the first value, `-to` the inclusive
last value, and `-step` the increment; an omitted step defaults to 1. A pair
such as `-ra 1 100 -ra` is a list of two nodes, not every node from 1 through
100. The spellings `-range` and `-node_set <name>` are not general range
syntax. See [Ranges](ranges.md).

## Degree-of-freedom names

A degree of freedom (dof) is one scalar unknown or derived value. Labels name
both the physical quantity and its component:

| Label family | Meaning |
|---|---|
| `-velx`, `-vely`, `-velz` | Velocity components in the global x, y and z directions. |
| `-disx`, `-disy`, `-disz` | Accumulated displacement components. |
| `-sigxx`, `-sigyy`, `-sigzz` | Normal stress components. |
| `-sigxy`, `-sigyz`, `-sigxz` | Shear stress components. |
| `-temp` | Temperature. |
| `-pres` | Groundflow pressure head in pressure units. |

`node_dof` stores the active dofs at a node. Derived quantities can appear in
`node_dof_calcul` or in integration-point and element records. A label is
available only when its physical field is active in the initialization part.
See the [Glossary](glossary.md) for the storage terms.

## Units and signs

The input does not select a unit system. Choose one consistent system for
coordinates, time, density, elastic moduli, forces and all other records. For
example, metres, seconds, kilograms and newtons imply pascals for stress and
elastic modulus; mixing millimetres with that system changes the numerical
meaning of the model.

Displacements, velocities and external force components are positive along
their named positive coordinate axes. Normal stress is positive in tension
and negative in compression; pore pressure follows the same
compression-negative convention. Gravity is a signed vector, so downward
gravity along y is written `force_gravity 0 -9.81` in a two-dimensional model.
Feature-specific exceptions or transformed quantities are defined on their
own pages.

## Element node numbering

Continuum elements with tensor-product geometry list their nodes with x
varying fastest, then y, then z:

- `bar2`: node 1 at the lower local x coordinate, node 2 at the higher one.
- `quad4`: `(x0,y0)`, `(x1,y0)`, `(x0,y1)`, `(x1,y1)`.
- `hex8`: the four `quad4` positions at z0, followed by the same four at z1.

![Tensor node order for bar2, quad4 and hex8](fig/element_node_order.svg)

This is not counter-clockwise face numbering. For example, a unit square has
connectivity `1 2 3 4` when nodes 3 and 4 are `(0,1)` and `(1,1)`. A unit cube
uses `1 2 3 4 5 6 7 8` with node 3 at `(0,1,0)` and node 7 at `(0,1,1)`.
See [Three-dimensional elements](element_3d.md) for a runnable `hex8` example.
