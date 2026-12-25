# group_truss_elasti_elongation_force_diagram

Gives an element group of trusses a force-elongation diagram instead of a linear stiffness.

**Status:** complete

## Description

`group_truss_elasti_elongation_force_diagram` replaces the linear elastic
law of a group of trusses by a diagram of the force as a function of the
elongation. The diagram is a list of pairs of a relative elongation and a
force.

The record is read in `truss()` (`truss.cc`) for every truss of the group.
The force is interpolated linearly from the diagram at the current relative
elongation `l`, which is the total elongation of the truss divided by its
initial length, and the result replaces the elastic force of the truss. The
material is therefore nonlinear elastic: on unloading the diagram is
followed back, and the force of a truss that returns to its initial length
is 0.

Outside the range of the diagram the force is 0.

Two other records of the group are ignored when the diagram is given:
`group_truss_elasti_young` and `group_truss_initial_force`. The force
limits of `group_truss_plasti` and the rope behaviour of
`group_truss_rope` still apply to the force of the diagram.

The record works both with `materi_displacement` and with
`materi_velocity_integrated`.

The group must be a truss group.

## Syntax

```
group_truss_elasti_elongation_force_diagram <index> <l_0> <F_0> <l_1> <F_1> ...
```

## Parameters

| Parameter | Meaning |
|---|---|
| `index` | Element group index. The group must exist and be a truss group. |
| `l_0` | Relative elongation of the first point of the diagram, that is, the elongation divided by the initial length of the truss. Dimensionless. |
| `F_0` | Force at that elongation, in force units. |
| `l_1, F_1, ...` | The next points of the diagram, in the same units. |

The values are read in pairs, so the number of values must be even and at
least 4. An odd number of values, or fewer than four, stops the run with
the message that the record needs pairs of a relative elongation and a
force.

## Example

A truss of length 2 with a diagram that stiffens and then softens:

```tochnog
echo -no
number_of_space_dimensions 1
materi_velocity
materi_displacement
materi_stress
end_initia
node 1 0.
node 2 2.
element 1 -truss 1 2
group_type 0 -truss
group_truss_area 0 1.
group_truss_elasti_young 0 100.
group_truss_elasti_elongation_force_diagram 0 -0.01 -20 0 0 0.01 10 0.02 15
bounda_dof 1 1 -velx
bounda_time 1 0.
bounda_dof 2 2 -velx
bounda_time 2 0.028
control_timestep 0 1. 1.
target_item 0 -element_truss_force 1 0
target_value 0 12. 1.e-8
end_data
```

The elongation of the truss is 0.028, so the relative elongation is 0.014,
and the diagram gives the force 12. The same truss with a linear stiffness
of 100 would carry the force 1.4.

## Notes

- When the group has a thermal expansion coefficient
  (`group_truss_expansion`) and the temperature changes, the diagram is
  entered with the mechanical elongation, that is, the total elongation
  minus the thermal one. A truss that is only heated and is free to expand
  therefore carries no force.

## Differences with the Professional version

- With `group_truss_expansion` and a temperature change, the GNU enters the
  diagram with the mechanical elongation, while the Professional uses the
  total elongation: a truss that is only heated carries a force in the
  Professional and none in the GNU. For a total strain of 0.014 with a
  thermal expansion coefficient of 1e-3 and a temperature change of 10, the
  GNU gives the force 4 and the Professional 12. See the
  `TRUSS-DIAGRAM-THERMAL` row of
  [DIVERGENCES-PROFESSIONAL.md](../DIVERGENCES-PROFESSIONAL.md).

## See also

- [group_truss_expansion](group_truss_expansion.md)
- [group_truss_memory](group_truss_memory.md)
- [control_truss_rope_apply](control_truss_rope_apply.md)
