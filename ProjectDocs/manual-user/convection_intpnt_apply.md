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
  points of the neighbouring elements:
  - meshes of bar, quad and hex elements only (tensor path): direction by
    direction with the neighbour across each face (and the diagonal
    neighbour at a corner);
  - meshes with any triangle, tetrahedron or prism (general path, every
    element of the mesh): linear interpolation on a triangle (2D) or
    tetrahedron (3D) of nearby integration points of the element and its
    neighbours that contains the upstream point (the Delaunay one among the
    nearest points).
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

- Elements: bar, quad and hex Lagrange elements (`-bar2/3/4`,
  `-quad4/6/9/16`, `-hex8/27/64`), triangles (`-tria3/6`), tetrahedra
  (`-tet4/10`) and prisms (`-prism6/12/15/18`), with every integration rule
  of these elements. Interface elements are not convected.
- With one integration point per element (default `-tria3` and `-tet4`)
  the step behaves like a first-order upwind scheme on the element
  centroids: at 0.1 element per step a Gaussian pulse (sigma 1.6
  elements) keeps 0.29 of its peak after 60 steps, against 0.44 with 2 x 2
  points on quad4. Use long steps, or `-maximal` points.
- Also convected, with the same weights: the undrained pressure
  (`element_intpnt_materi_undrained_pressure`; 0 from an element without
  it), the damage effective stress (internal record; a point that has not
  stored one yet contributes its stress) and the initial hardsoil gammap
  (`element_intpnt_materi_plasti_hardsoil_gammap_initial`, one value per
  element: the mean over its points; values not initialised yet, -1, are
  left out).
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
diagonal flow), `..._hex1` (hex8), `..._tria1` (tria3), `..._tet1` (tet4),
`..._prism1` (prism6), `..._mixed1` (quad4 and tria3 in one mesh),
`..._tria_2d1` (distorted tria3 mesh, diagonal flow), `..._undrained1`,
`..._gammap1`, `..._damage1` (side records).

## Differences with the Professional version

The Professional 02-08-2026 has no such record: it keeps the state at the
points (class C, DIVERGENCES CONVECTION-INTPNT-APPLY). Without the record
the GNU does the same.
