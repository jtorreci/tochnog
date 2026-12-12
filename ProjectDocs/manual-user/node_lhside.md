# node_lhside

## Description

`node_lhside` is the nodal left-hand side (diagonal) record of the last
element loop of a step, printed in the database (`.dbs`) per node and per
principal unknown, next to [node_rhside](node_rhside.md).

- Velocity (and the other solved) components: 0 for an ordinary
  continuum model, with the Bi-CG and the Pardiso solvers alike. Node
  springs and dampers (`node_stiffness`, `node_damping`) and contact
  penalties add their diagonal terms here.
- Recovered material components (stress, total / elastic / plastic
  strain, the per-model plastic strains, `materi_plasti_kappa`,
  `materi_plasti_f`, `materi_work`): the recovery denominator, the number
  of adjacent elements, whatever their size. For these components
  `node_rhside = node_lhside * node_dof`.

The record is reset at the start of every iteration, so a `node_lhside`
read from an input or restart file has no effect.

## Why it is useful

It completes the recovered nodal fields of `node_rhside`: dividing the
two gives the nodal value, and the count shows how many elements meet at
a node.

## Example

```
materi_velocity
materi_strain_total
materi_stress
...
element 1 -quad4 1 2 4 5
element 2 -quad4 2 3 5 6
```

Node 2, shared by both elements, prints `node_lhside 2 0 0 2 2 ... 2`.

## Differences with the Professional version

None known for the measured cases (2 quad4 elements of widths 1 and 3,
elastic and von Mises, Bi-CG and Pardiso; Professional 02-08-2026).
Without `materi_stress` the GNU strain components keep the internal
incremental weights (sum of volume x weight / dt); this case was not
measured on the Professional.
