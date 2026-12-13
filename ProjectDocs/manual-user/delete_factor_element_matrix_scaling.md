# delete_factor_element_matrix_scaling

## Description

Controls how a partially deleted element keeps contributing to the
equilibrium when its delete factor is between 0 and 1 (a full removal uses
the plain `delete_element` path instead).

This behavior is reached through:

- `control_mesh_delete_geometry_factor` — progressive removal of the
  elements that fall inside a geometry (see the mesh-delete family).
- `group_materi_failure_crunching` and
  `group_materi_failure_void_fraction` — elements marked for removal by a
  failure criterion.

## Semantics

For an element with `element_delete_factor` `f`:

- the internal force released at the moment the element is first marked
  (the frozen released-stress right-hand side) is scaled by `f` and applied
  as a nodal load from then on;
- the element contributes **nothing else** to the system: its stiffness
  matrix and its lumped nodal-stress weight are zero.

With `f = 1` the element is untouched. With `f = 0` it is fully removed.
Intermediate values let a deleted region relax its load progressively, which
is how the Professional reproduces the `delete3` test (the stress in the
remaining element settles at `f` times the initial stress) and the `mpc5`
test (the released load reaches the tied linear element in the same solve).

## Released load and nodes without stiffness (C145, 2026-12-04)

- The released load is evaluated in the state at the start of the step in
  which the element is first marked: its old displacement and stress, plus
  the body force. At equilibrium it is zero, so a deletion that starts after
  a loaded step releases only what the remaining mesh has to carry. Before
  C145 the GNU used the step predictor (new velocity = old velocity) and
  froze about twice the stress force.
- A node that lies only in deleted elements, such as an interior node of a
  deleted region, has no stiffness. Its solver diagonal is replaced by the
  time increment, so each iteration adds `load / dt` to its velocity, as in
  the Professional 02-08-2026. Like the Professional, the first iteration of
  a step does not change it, nor does the second iteration of the step that
  freezes the released load. The first step of a control index that
  follows another one starts its velocity again from zero (the initial
  velocity of the first control index is kept). Before C145 the GNU used the diagonal 1e-8 and gave
  velocities about 1e8 times too large (vely -8.8e9 against -740).
- `control_timestep_iterations` defaults to 3 with
  `control_mesh_delete_geometry`, as the Professional.

Example (`validation-suite/test-2026/delete_gravity_stiffless1.dat`):

```
group_materi_density 0 2.
force_gravity 0 -10.
control_timestep 0 0.1 0.4
control_mesh_delete_geometry 0 -geometry_quadrilateral 7
control_mesh_delete_geometry_factor 0 0.2 0.6
control_mesh_delete_geometry_direct 0 -no
```

Node 7, which lies only in the four partially deleted elements, ends with
vely -740 and disy -184, as the Professional.

## Notes

- The frozen released load is a constant, so the element must not keep a
  stiffness in the solve: a residual stiffness would respond to the strain
  while the internal force is frozen, which breaks the one-pass Newton
  cancellation of the staggered solve and makes the released load relax
  geometrically instead of settling in the test's own iteration count.
- Because the element no longer updates its nodal stress, the stress of a
  node that only belongs to deleted elements stays at its value at the
  moment of deletion; a node shared with a surviving element takes the
  surviving element's stress. This matches the Professional's field.
- For non-conforming interfaces (MPC ties) the released stress of a slave
  node is redistributed to its masters by the tie elimination, in the same
  solve; see the mpc family.
