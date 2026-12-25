# convection_intpnt_apply

Carries the integration-point state of a material with the material velocity on a mesh fixed in space.

**Status:** GNU extension

## Description

On a mesh that is fixed in space with `convection_apply -yes`, the material flows through the mesh. Without this record the state stored at the integration points (stress, elastic, plastic and total strain, kappa, damage, history variables, Maxwell stresses) stays at the same points while the material moves on. That is harmless for a fluid, but wrong for a solid with memory, such as a forming process, steady rolling or a soil that flows through a fixed mesh.

With `convection_intpnt_apply -yes` the state travels with the material. Before a time step is solved, the state of an integration point is taken from the point the material comes from, x - v dt (a semi-Lagrangian step). The material update of the step then starts from the moved state.

The record is read in `convect_intpnt_state()` in `map.cc`, which `top()` calls at the start of every time step.

## Syntax

```
convection_intpnt_apply switch
```

`switch` is `-yes` or `-no`.

`convection_intpnt_apply` is an INTEGER record of one value without an index; see `db_records_initialize()` in `db_records.cc`.

## Parameters

| Parameter | Meaning |
|---|---|
| `switch` | `-yes`: the integration-point state is carried with the material velocity. `-no` (default): the state stays at the integration points. |

The record acts only when `materi_velocity` is an initialised dof, the material convection is on (`convection_apply -yes` or `control_convection_apply`) and the time step is positive. A direction in which the mesh or the node follows the material (`mesh -follow_material`, `node_mesh`) and a node with `node_convection_apply -no` contribute no convective velocity; the nodal convective velocity is the material velocity minus `node_remesh_velocity`.

## Example

```tochnog
(
A stress pulse on a mesh fixed in space; the integration-point state
is carried with the material velocity of 1 in x.
)
echo -no
number_of_space_dimensions 2
materi_velocity
materi_stress
end_initia
mesh -fixed_in_space -fixed_in_space
inertia_apply -no
convection_apply -yes
convection_intpnt_apply -yes
node 0 0 0
node 1 0.25 0
node 2 0.5 0
node 3 0.75 0
node 4 1 0
node 5 1.25 0
node 6 1.5 0
node 7 1.75 0
node 8 2 0
node 9 0 1
node 10 0.25 1
node 11 0.5 1
node 12 0.75 1
node 13 1 1
node 14 1.25 1
node 15 1.5 1
node 16 1.75 1
node 17 2 1
node_dof 0 1. 0. 0 0 0 0 0 0
node_dof 1 1. 0. 0 0 0 0 0 0
node_dof 2 1. 0. 0 0 0 0 0 0
node_dof 3 1. 0. 0 0 0 0 0 0
node_dof 4 1. 0. 0 0 0 0 0 1
node_dof 5 1. 0. 0 0 0 0 0 0
node_dof 6 1. 0. 0 0 0 0 0 0
node_dof 7 1. 0. 0 0 0 0 0 0
node_dof 8 1. 0. 0 0 0 0 0 0
node_dof 9 1. 0. 0 0 0 0 0 0
node_dof 10 1. 0. 0 0 0 0 0 0
node_dof 11 1. 0. 0 0 0 0 0 0
node_dof 12 1. 0. 0 0 0 0 0 0
node_dof 13 1. 0. 0 0 0 0 0 1
node_dof 14 1. 0. 0 0 0 0 0 0
node_dof 15 1. 0. 0 0 0 0 0 0
node_dof 16 1. 0. 0 0 0 0 0 0
node_dof 17 1. 0. 0 0 0 0 0 0
element 0 -quad4 0 1 9 10
element 1 -quad4 1 2 10 11
element 2 -quad4 2 3 11 12
element 3 -quad4 3 4 12 13
element 4 -quad4 4 5 13 14
element 5 -quad4 5 6 14 15
element 6 -quad4 6 7 15 16
element 7 -quad4 7 8 16 17
bounda_dof 0 -ra 0 9 -ra -velx
bounda_time 0 0. 1. 100. 1.
bounda_dof 1 -ra -from 0 -to 8 -ra -vely
bounda_time 1 0. 0. 100. 0.
group_type 0 -materi
group_materi_memory 0 -updated_linear
group_materi_elasti_young 0 1.
group_materi_elasti_poisson 0 0.
global_element_dof_from_node_dof -yes
control_timestep 10 0.25 0.5
end_data
```

The initial `sigzz` pulse sits at x = 1.0 (elements 3 and 4). In two steps of 0.25 with velocity 1 it moves 0.5: in `element_intpnt_dof` of the `.dbs` it is in elements 5 and 6. Without the record the pulse stays in elements 3 and 4.

## Notes

- Inside the hull of the integration points of an element the state is interpolated over those points. Between that hull and a face, the state is blended with the integration points of the neighbouring elements across each crossed face; on a mesh of bar, quad and hex elements the blend is a tensor product of the directions, on a mesh with a triangle, tetrahedron or prism element a local simplex of nearby points is used.
- All weights are non-negative, so the new state is a weighted average of the old states: no new maximum or minimum appears. With zero velocity the state is unchanged.
- A point whose upstream point lies outside the mesh (the inflow boundary) keeps its state and feeds it downstream at every step. The state at the inflow points is the inflow boundary condition.
- Elements: bar, quad and hex Lagrange elements (`-bar2/3/4`, `-quad4/6/9/16`, `-hex8/27/64`), triangles (`-tria3/6`), tetrahedra (`-tet4/10`) and prisms (`-prism6/12/15/18`), with every integration rule of these elements; see `conv_ip_layout()` and `element_intpnt_supported()` (`polynom.cc`). Interface elements are not convected.
- With one integration point per element (the default `-tria3` and `-tet4`) the step behaves like a first-order upwind scheme on the element centroids and adds more diffusion than a rule with several points; prefer long steps.
- Also moved with the same weights: the undrained pressure (`element_intpnt_materi_undrained_pressure`), the damage effective stress (`element_intpnt_materi_stress_effective`) and the initial hardsoil gammap (`element_intpnt_materi_plasti_hardsoil_gammap_initial`, one value per element, the mean over its points).
- The nodal history dofs other than stress and kappa keep their own nodal convection.

## Differences with the Professional version

- The Professional has no such record: the integration-point state stays at the points. Without the record the GNU does the same. Id: `CONVECTION-INTPNT-APPLY`, see [DIVERGENCES-PROFESSIONAL.md](../DIVERGENCES-PROFESSIONAL.md).

## See also

- [convection_apply](convection_apply.md)
- [mesh](mesh.md)
- [nodal_stress_recovery](nodal_stress_recovery.md)
