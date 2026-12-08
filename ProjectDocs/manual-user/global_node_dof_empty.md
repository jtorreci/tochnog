# global_node_dof_empty

## Description

Input record (manual Professional 6.552):

```
global_node_dof_empty switch
```

- `-yes` (default): the dofs of a node that is only connected to empty
  elements are set to zero.
- `-no`: they are not set to zero; the node keeps its values, except the
  velocity: each velocity component that no `bounda_dof` prescribes is 0
  and its displacement does not change (the node has no stiffness).

An element is empty when its group has `group_type` `-empty` (or only
`-empty` / `-none` types), or when its group has a `group_time` record and
is not alive at the end of the time step. The zeroing is done at the end of
every time step. Nodes that belong to no element at all are not touched.

The displacement is not set to zero: it keeps the value of the start of the
step (the zero velocity adds no increment), as in the Professional (see
below). The integrated velocity (`materi_velocity_integrated`) is kept
the same way (EMPTY-NODE-VELI, 2026-12-06, Professional 02-08-2026:
`group_time` death pair, dead nodes veliy -2e-3).

With `-yes` a node whose elements are all inactive (`group_time`,
`mesh_activate_gravity_method -method1`) is also not driven by its
`bounda_dof`; with `-no` its `bounda_dof` is applied (Professional
02-08-2026, C39-DEATH).

## Why it is useful

A node that only touches empty (not yet built, excavated, dead) elements has
no stiffness and no material; its stresses, strains, temperatures, ... would
otherwise keep stale or input values in the output and in plots.

## Parameters

- `switch`: `-yes` or `-no`.

## Example

`validation-suite/test-2026/global_node_dof_empty1.dat`: two quad4, the
second one in group 1 with `group_type 1 -empty`; nodes 3 and 6 belong only
to the empty element and have `node_dof` 1.1 .. 2.9 in the input. After the
step:

```
node_dof  3  0 0 1.3 1.4 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0
```

(velocity 0, displacement kept, strains / stresses / kappa / work /
temperature 0), equal to the Professional 02-08-2026.
`global_node_dof_empty2.dat` (`-no`) keeps the input values (velocity 0,
displacement kept); `global_node_dof_empty_no_velocity1/2` (`-no` with a
dead `group_time` group, and with one prescribed velocity component);
`global_node_dof_empty3.dat` uses a dead `group_time` group instead.

## Differences with the Professional version

- The manual says that "the dof's in a node are set to zero"; the
  Professional 02-08-2026 keeps the displacement. The GNU keeps it too
  (project-owner decision 2026-11-03: a zeroed displacement would put the
  nodes of an element that becomes active again back at their start
  position, possibly inside the deformed neighbouring elements;
  DIVERGENCES GLOBAL-NODE-DOF-EMPTY-DISPLACEMENT, class A).
- With `-no` the velocity of such a node = the Professional 02-08-2026
  (NODE-NO-STIFFNESS-VELOCITY closed 2026-11-27): 0 and no displacement
  increment, a prescribed component driven. Before, the GNU kept the
  velocity and the displacement grew by v*dt every step.
- Groups excluded by `mesh_element_group_apply` /
  `control_mesh_element_group_apply` are not empty: they keep their state
  (the Professional ignores that record outside index 0).
- Elements found empty by `materi_density` / `materi_diffusion`
  (`element_empty -yes`) are not counted (the zeroing would remove the
  density of the region that is being filled); not compared with the
  Professional.
