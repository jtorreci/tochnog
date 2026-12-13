# derivatives

## Description

`derivatives` in the initialisation part adds, for every unknown, its
spatial derivatives as extra nodal dofs: `-xtemp`, `-ytemp`, `-ztemp` for
`-temp`, `-xvelx` for `-velx`, and so on. A time derivative (`-ttemp`)
is added too. The derivatives are output values: they are computed at
the integration points of the elements and averaged in the nodes.

## Uso

```
number_of_space_dimensions 1
derivatives
materi_velocity
condif_temperature
end_initia
```

The derivative records then appear in `dof_label` and in every
`node_dof` record, and they can be used in `target_item`,
`control_print` and the post-processing like any other dof.

## Parámetros

None. The keyword has no values.

## Geometry and groups

- The derivatives use the CURRENT geometry of the element. With a moving
  mesh (`mesh -follow_material`) a bar stretched from length 1 to 2 with
  temperatures 0 and 1 gives `xtemp = 0.5`, for any step size.
- Elements of a `group_type -empty` group contribute no derivatives: a
  node that only belongs to such elements gets 0.
- The GNU computes the derivatives of every unknown in every element, also
  of the unknowns that the group does not solve (for example `-xvelx` in a
  `-condif` group without `-materi`).

## Ejemplo

Self-checking inputs in `validation-suite/test-2026/`:

- `derivatives_empty_group1.dat`: sfnet `temp4` with a `-empty` group,
  node 1 `xtemp 0`.
- `derivatives_mesh_follow1.dat`: `-condif` group, `mesh -follow_material`,
  bar stretched from 1 to 2 in two steps, node 1 `xtemp 0.5`.

## Differences with the Professional version

- **Moving mesh** (DERIV-MESH-LAG, class D, owner decision 2026-11-28):
  the Professional 02-08-2026 computes the derivatives with the geometry
  at the start of the last step. In the stretched bar above it gives
  1 / 0.6667 / 0.5714 / 0.5263 with 1 / 2 / 4 / 10 steps instead of 0.5.
- **Derivatives of unknowns the group does not solve** (DERIV-ALL-DOFS,
  class C): the Professional prints 0 for them (a `-condif` group gives
  `xvelx 0`), the GNU prints the derivative of the nodal field (`xvelx 1`).
- The sfnet targets of `temp4` / `temp5` (`xtemp 0.5` with a `-empty`
  group) encoded the legacy GNU. The GNU now gives 0 as the Professional
  (F3-CONDIF closed 2026-11-28).
