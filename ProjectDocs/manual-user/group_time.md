# group_time

## Description

`group_time index birth_time death_time` (manual Professional 6.769)
makes the elements of element group `index` active only between two
times. An element is active in a time step that ends at `t` when
`birth_time < t <= death_time` (and at `t = 0` when `birth_time = 0`).
Before its birth and after its death the element adds no stiffness, mass
or load. Useful for staged construction: a strut, a layer or a member
that is added (or removed) during the calculation.

## Parameters

| Parameter | Meaning |
|---|---|
| `index` | element group |
| `birth_time` | time after which the group becomes active |
| `death_time` | time after which the group is inactive again (use a large value, e.g. `1.e20`, for "never") |

## Nodes of inactive elements (since 2026-10-06)

A node whose elements are ALL inactive at the current time (the group is
not yet born, or already dead) is not driven by a `bounda_dof` /
`bounda_unknown` record: the prescribed value is not applied to it, and
the node stays at rest until one of its elements is active. A node that
also belongs to an active element follows its boundary condition as
usual. Nodes that belong to no element at all are not affected by this
rule. This follows the Professional 02-08-2026 (the manual is silent).
With the default `global_node_dof_empty -yes` such a node is at rest
(velocity 0, displacement kept), also after the death of the group. With
`global_node_dof_empty -no` its `bounda_dof` / `bounda_unknown` records
are still applied (Professional 02-08-2026, C39-DEATH 2026-11-26); a free
node keeps its velocity.

## Example

```
number_of_space_dimensions 1
materi_velocity
materi_displacement
end_initia
node 1  0
node 2  1
element 1  -truss 1 2
group_type 0  -truss
group_truss_memory 0 -total_linear
group_truss_area 0  1.0
group_truss_elasti_young 0  1.0
group_time 0  1. 1.e20
bounda_dof   0  1 -velx
bounda_time  0  1.e-1
control_timestep 0  5.e-1 2.
end_data
```

The truss is born at `t = 1`. Node 1 has a prescribed velocity 0.1 from
`t = 0`, but it stays at rest until the truss is born; at `t = 2` both
nodes have `disx = 0.1` (Professional test `other/truss8`).

## Differences with the Professional version

None known for the nodes of inactive elements (C39-DEATH closed
2026-11-26: birth, death, `global_node_dof_empty -yes` / `-no`, free and
bounded nodes measured on the Professional 02-08-2026).

Nodal stress at a birth with `materi_strain_total` (STRESS-RECOVERY-BIRTH,
closed 2026-12-06): the node shared by the born element and the older
ones gets the weighted average of the current point stresses, as the
Professional (two quad4 stacked, the upper one born after t = 1, gravity
-1: middle node sigyy -1, before -1.25). Test
`test-2026/group_time_stress_recovery1`.

Nodal stress at a death with `materi_strain_total` (2026-12-06): a node
the dead element shared with surviving ones gets the weighted average of
the surviving point stresses, as the Professional (same pair, the upper
one dead after t = 1: middle node sigyy -0.5, before 0). Tests
`test-2026/group_time_stress_recovery_death1` and `_death2`. Since
STRESS-RECOVERY-INCREMENTAL was closed (2026-12-06) the nodal stress uses
the absolute recovery in every case, so births and deaths need no special
handling any more (see nodal_stress_recovery).

Nodal strains (`materi_strain_total`, `materi_strain_elasti`,
`materi_strain_plasti` and the per-model plastic strains) at a birth or a
death (STRAIN-RECOVERY-BIRTH, closed 2026-12-06): the same weighted
average of the current point strains as the stress, as the Professional
(birth pair: middle node eptyy / epeyy -1e-3, before -1.25e-3; death pair
-5e-4, before 0). Tests `test-2026/group_time_strain_recovery_birth1`,
`_death1`, `_plasti1`.

The integrated velocity (`materi_velocity_integrated`) of the nodes of a
dead group is kept, as the displacement (EMPTY-NODE-VELI, closed
2026-12-06, = Professional: death pair, dead nodes veliy -2e-3).
