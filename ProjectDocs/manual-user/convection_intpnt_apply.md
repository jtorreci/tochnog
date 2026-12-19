# convection_intpnt_apply

## Description

GNU extension (C73, 2026-12-19). On a mesh fixed in space with
`convection_apply -yes`, the material flows through the mesh. Without this
record the integration-point state (stress, elastic / plastic / total
strains, kappa, damage, history variables, Maxwell stresses, ...) stays at
the integration points while the material moves on. The Professional
02-08-2026 behaves the same way. That is harmless for a fluid but wrong for a
solid with memory (Eulerian forming, steady rolling, a soil flowing through a
fixed mesh).

With `convection_intpnt_apply -yes` the state moves with the material. At the
start of every time step each integration point takes the state found at the
point the material comes from, x - v dt (a semi-Lagrangian step). The
material update of the step then runs on the moved state.

## Usage

```
convection_intpnt_apply -yes
```

| Value | Meaning |
|---|---|
| `-no` (default) | The state stays at the integration points (as the Professional). |
| `-yes` | The state is carried with the material velocity. |

The record has no index. It acts only when `materi_velocity` is a dof,
convection is on (`convection_apply -yes` or `control_convection_apply`)
and the mesh is fixed in space in at least one direction. Directions that
follow the material (`mesh -follow_material`, `node_mesh`) and nodes with
`node_convection_apply -no` contribute no velocity.

## How the state is interpolated

- Inside the region covered by the integration points of an element, the
  state is interpolated linearly between those points.
- Between that region and a face, the state is blended with the integration
  points of the neighbouring element across the face (and with the diagonal
  neighbours at a corner).
- All weights are non-negative, so the new state is a weighted average of old
  states: no new maximum or minimum appears. With a convex yield surface and
  the same hardening, a stress on or inside the surface stays admissible.
- With zero velocity the state is unchanged.

## Accuracy and time step

The step is stable for any time step. It is exact when the material moves a
whole number of elements per step (for 2 Gauss points per direction, one
element length per step). With smaller steps each step adds a little
diffusion: on the test of `convection_intpnt_apply_step1` (0.4 element per
step) the peak of a pulse 2 elements wide drops from 1 to 0.88 after 20
steps. Prefer few, long steps (a Courant number around 1 or larger).

## Inflow

A point whose upstream point lies outside the mesh (the inflow boundary)
keeps its state, and it keeps feeding that state downstream at every step.
In effect the state at the inflow points is the inflow boundary condition.

## Limits

- Elements: bar (1D), quad (2D) and hex (3D) Lagrange elements (`-bar2/3/4`,
  `-quad4/6/9/16`, `-hex8/27/64`) with a tensor integration rule. A model
  with another continuum element (triangles, tetrahedra, prisms) and the
  record stops with
  `Error: convection_intpnt_apply supports bar, quad and hex elements only`.
  Interface elements are not convected.
- Not convected: the damage effective stress, the undrained pressure and
  the initial hardsoil gammap records.
- The nodal history dofs other than stress and kappa (plastic strains,
  history variables, ...) keep their own nodal convection, which the GNU
  applies whatever this record says.

## Example

```
number_of_space_dimensions 2
materi_velocity
materi_stress
end_initia
mesh -fixed_in_space -fixed_in_space
convection_apply -yes
convection_intpnt_apply -yes
global_element_dof_from_node_dof -yes
...
control_timestep 10 0.25 2.0
```

Full examples: `validation-suite/test-2026/convection_intpnt_apply1.dat`
(1D strip, exact at one element per step), `..._step1` (0.4 element per
step), `..._rest1` (zero velocity), `..._2d1` (distorted quad4 mesh,
diagonal flow), `..._hex1` (hex8), `..._tria1` (the error for triangles).

## Differences with the Professional version

The Professional 02-08-2026 has no such record: it keeps the state at the
points (class C, DIVERGENCES CONVECTION-INTPNT-APPLY). Without the record
the GNU does the same.
