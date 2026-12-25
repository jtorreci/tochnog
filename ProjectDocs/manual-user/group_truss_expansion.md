# group_truss_expansion

Gives an element group of trusses a thermal expansion coefficient.

**Status:** complete

## Description

`group_truss_expansion` is the thermal expansion coefficient of the material
of a group of trusses. A temperature increment `dT` produces a free
incremental length of `alpha * dT * L0`, where `L0` is the initial length of
the truss. The force of the truss is built only from the mechanical stretch
that remains after the free thermal expansion is subtracted, so a truss that
is prevented from expanding while its temperature rises develops a
compressive force of `-E * A * alpha * dT`.

The record is read in `truss()` (`truss.cc`) for every truss of the group.
The temperature of the truss is the average of the temperatures of its
nodes, which are the `condif_temperature` dofs when a thermal analysis is
active.

Use the record for a truss that carries a pretension or a thermal load, for
example a tendon or a cable in a structure that warms up.

The group must be a truss group.

## Syntax

```
group_truss_expansion <index> <alpha>
```

## Parameters

| Parameter | Meaning |
|---|---|
| `index` | Element group index. The group must exist and be a truss group. |
| `alpha` | Thermal expansion coefficient, in 1/K. A temperature increment `dT` gives a free incremental length `alpha * dT * L0`. Without the record the expansion of the group is 0. |

## Example

A truss of length 1 between two fixed nodes, heated by 10 units, with a
stiffness of 100 and an area of 1:

```tochnog
echo -no
number_of_space_dimensions 1
condif_temperature
materi_velocity
materi_displacement
materi_stress
end_initia
node 1 0.
node 2 1.
element 1 -truss 1 2
group_type 0 -truss
group_truss_area 0 1.
group_truss_elasti_young 0 100.
group_truss_expansion 0 1.e-3
bounda_dof 0 -ra 1 2 -ra -velx
bounda_time 0 0. 0. 1. 0.
bounda_dof 1 -ra 1 2 -ra -temp
bounda_time 1 0. 0. 1. 10.
control_timestep 0 1. 1.
target_item 0 -element_truss_force 1 0
target_value 0 -1. 1.e-8
end_data
```

The truss carries the compressive force -1, which is
`-E * A * alpha * dT` with a stiffness of 100, an area of 1, an expansion
coefficient of 1e-3 and a temperature change of 10. A truss that is free to
expand carries no force.

## Differences with the Professional version

No known differences. The thermal expansion of a truss is the one of the
manual of the Professional: the free incremental length is `alpha * dT * L0`
and the force follows from the mechanical stretch that remains.

The combination of this record with
`group_truss_elasti_elongation_force_diagram` has a difference; see
[group_truss_elasti_elongation_force_diagram](group_truss_elasti_elongation_force_diagram.md).

## See also

- [group_truss_elasti_elongation_force_diagram](group_truss_elasti_elongation_force_diagram.md)
- [group_truss_memory](group_truss_memory.md)
