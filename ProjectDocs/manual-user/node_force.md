# node_force

Applies a discrete external force at a node in every time step.

**Status:** complete

## Description

`node_force` is a concentrated external load on one node, one component per space direction. A positive component is a load along +x, +y or +z, in the same sense as [force_point](force_point.md). The force is added to the load side of the equilibrium equations of the node at every assembly, so it acts in every time step and has no time diagram of its own.

Use it for a point load that acts on a node of the mesh, such as a wheel load, a cable anchor or a reaction that you know from hand calculation.

The record is read in `parallel_new_dof_before()` in `dof.cc`; its definition is `NODE_FORCE` in `db_records.cc`, an array of `ndim` values with `data_required` node. The model needs `materi_velocity`.

## Syntax

```
node_force <node> <fx> [<fy> [<fz>]]
```

The record has no separate index: its index is the node number. It holds one value per space dimension, so one value in a 1D model, two in 2D and three in 3D.

## Parameters

| Parameter | Meaning |
|---|---|
| `node` | Number of the node that carries the load. |
| `fx fy [fz]` | Force components, one per space direction. A positive component is an external load along +x, +y, +z. A component that is not given counts as zero. |

## Example

A unit square of one `-quad4` element, fixed in x on the left edge and in y on the bottom edge, loaded with 1 along +x at each of the two free nodes 2 and 4:

```tochnog
echo -no
number_of_space_dimensions 2
materi_velocity
materi_displacement
materi_stress
end_initia
node 1  0 0
node 2  1 0
node 3  0 1
node 4  1 1
element 1  -quad4 1 2 3 4
group_type 0  -materi
group_materi_elasti_young 0  1.
group_materi_elasti_poisson 0  0.
group_materi_memory 0  -total_linear
bounda_dof 0  1 -velx
bounda_dof 1  3 -velx
bounda_dof 2  1 -vely
bounda_dof 3  2 -vely
bounda_time 0  0. 0. 1. 0.
bounda_time 1  0. 0. 1. 0.
bounda_time 2  0. 0. 1. 0.
bounda_time 3  0. 0. 1. 0.
node_force 2  1. 0.
node_force 4  1. 0.
control_timestep 0  1. 1.
end_data
```

`node_dof 2` in the database holds `velx` 2 and `disx` 2: the element carries a total axial force of 2 and `sigxx` is 2.

## Output

`node_force` does not produce a record of its own. The load appears in the nodal right hand side of the velocity degrees of freedom, `node_rhside`, which is in the database of every run; see [node_rhside](node_rhside.md).

The program itself writes `node_force` records when elements are removed by `control_mesh_cut_geometry` and the cut forces are kept: the forces of the deleted elements on the remaining nodes are stored as `node_force` on those nodes, per direction that the switch `control_mesh_cut_node_force` allows. See [control_mesh_cut_geometry](control_mesh_cut_geometry.md).

## Notes

- The record needs `materi_velocity`; without it the run stops with an error in the initialization check of `check.cc`.
- The load is applied in every time step at its full value. To scale a load in time, use a record of the family of [force_point](force_point.md) or a boundary force of [bounda_dof](bounda_dof.md) with a time diagram.
- On a node whose degree of freedom is prescribed by a boundary condition the load has no effect: a prescribed degree of freedom keeps its prescribed value.

### node_mass

`node_mass <node> <mx> <my> [<mz>]`: discrete nodal mass, `ndim` values. Its gravity load, the mass times `force_gravity`, acts in every analysis; its inertia term enters the equations only when the inertia is applied (`options_inertia -yes`, or `control_options_inertia -yes` in the control index). Both are read in `parallel_new_dof_before()` in `dof.cc`.

### node_inertia

`node_inertia <node> <ix> <iy> [<iz>]`: output record with `ndim` values, filled in `element_loop()` in `elem.cc` from the material loop in `general.cc`. When `materi_velocity` is active the program writes it at every node with the inertia force of the material at that node, that is minus the lumped material mass times the acceleration, per velocity direction. The gravity share and `node_mass` are not part of it, and a node with a prescribed velocity is filled like any other node. Its sum over the nodes is `post_materi_inertia_summed`.

### node_slide

`node_slide <node> <slide_number>`: makes the node a member of the slide geometry with that index even when the node is not on the geometry itself; the normal of the slide still comes from the slide geometry. See [slide_geometry](slide_geometry.md).

### node_static_pressure, node_dynamic_pressure, node_total_pressure

`node_static_pressure <node> <value>`, `node_dynamic_pressure <node> <value>` and `node_total_pressure <node> <value>`: overrides of the pressures that `post_calcul` derives from the phreatic level; the record value is used instead. They need `groundflow_pressure`; they are read in `calcul.cc`.

## Differences with the Professional version

- `node_inertia` and `node_mass`: the GNU record `node_inertia` holds `ndim` values (the layout row `NODE-INERTIA` of [DIVERGENCES-PROFESSIONAL.md](../DIVERGENCES-PROFESSIONAL.md)); the Professional record holds one value per degree of freedom, so a record with `ndim` values is an error there. A `node_mass` never fills `node_inertia`.

## See also

- [force_point](force_point.md)
- [node_rhside](node_rhside.md)
- [node_lhside](node_lhside.md)
- [control_mesh_cut_geometry](control_mesh_cut_geometry.md)
- [bounda_dof](bounda_dof.md)

## History

The sense of the load, external along +force, was aligned with the Professional; before that the program applied `node_force` in the opposite direction. The fill of `node_inertia` and the gating of `node_mass` follow the Professional as well.
