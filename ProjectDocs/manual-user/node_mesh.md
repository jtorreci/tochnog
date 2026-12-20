# node_mesh

## Description

`node_mesh index switch_0 switch_1 ...` (manual Professional 6.891) is
`mesh` for one node: it overrules the `mesh` record for node `index`, per
dimension. Useful to keep single nodes fixed in space (or let them follow
the material) in a model with `materi_velocity` and no
`materi_displacement`.

## Syntax

    node_mesh  index  switch_0 [switch_1 [switch_2]]

- `index`: node number.
- `switch_i`: `-follow_material` or `-fixed_in_space`, one per space
  dimension (as `mesh`). Fewer words stop the run ("Problem reading :
  node_mesh"), as in the Professional 02-08-2026.

## Effect

- Node motion: a `-follow_material` direction moves the node with its
  velocity, a `-fixed_in_space` one keeps it.
- Convection: the material convection term is left out of the equations
  of a node that follows the material in that direction (when
  `convection_apply` is `-yes`).

## Example

`validation-suite/test-2026/node_mesh1.dat`: a quad4 moving with
velocity (1, 1) for 1 s, `mesh -fixed_in_space -fixed_in_space`,
`node_mesh 4 -follow_material -fixed_in_space`: node 4 ends at (2, 1),
the other nodes stay.

## Differences with the Professional version

- Node motion: equal (probes c163, 1D and 2D).
- Convection when the nodes of one element mix `-follow_material` and
  `-fixed_in_space`: the GNU is close to but not equal to the Professional
  (1D condif bar, 3 steps: 0.950 / 0.681 / 0.536 against 0.945 / 0.705 /
  0.545; before C163 the GNU ignored the record: 0.975 / 0.9 / 0.675).
  Deliberate (class A `C163-NODE-MESH-MIXED`, 2026-12-20): the GNU
  switches the material convection off in the rows of a following node;
  no simple scheme reproduces the Professional and there is no analytic
  reference, so the GNU rule is kept.
- `beam`, `truss`, `spring`, `conspr` and contact still read only the
  global `mesh`.
