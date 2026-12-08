# global_element_dof_apply

## Description

`global_element_dof_apply switch` (manual Professional 6.553; the GNU
also accepts its older name `options_element_dof`):

- `-yes` (default): dofs like strains, stresses and history variables are
  kept in the element integration points (`element_intpnt_dof`); each element
  uses its own values. They are also averaged to the global nodes, for
  output and plotting.
- `-no`: the elements use the averaged nodal values and keep nothing of
  their own. This is an approximation: see "Why `-no` drifts" below.
- `-only`: as `-yes`, but the non-principal dofs are NOT added to the
  global nodes: the nodal strains/stresses keep their initial values,
  only the integration points hold the state.

Principal dofs (velocities, temperature, pressure, ...) always live on
the nodes.

## Why `-no` drifts

In a displacement finite element solution the displacements are
interpolated with the shape functions, but the stresses are derived from
them (sigma = D B u): they are discontinuous between elements and not in
the space of the shape functions. One value per node is a projection of
that field (an average at the shared nodes) and cannot be inverted:
interpolating the nodal stresses back to the integration points does not
return the original values (two `-quad4`: sigyy -14.75 and -4.79 on both
sides of the shared edge come back as -10.98 and -8.86). With `-no` every
step starts from that smoothed field, which is not in equilibrium with the
load, so the displacements drift with the number of steps even for a
constant load and a linear elastic material (column of two `-hex27` under
self-weight: disz -0.019301 after 1 step, -0.020074 after 50; with `-yes`
-0.019301 for any number of steps). When to use `-no`: only to save memory
in large linear calculations solved in one step (there the integration
point stresses are D B u and the nodal projection is output only, so
`-no` = `-yes`). With several steps, plasticity or any history variable,
use the default `-yes`. With `control_mesh_map`, `-yes` projects the state to
the nodes only once per map (see [control_mesh_map](control_mesh_map.md)).

## Usage

```
global_element_dof_apply switch
```

## Example

```
global_element_dof_apply -only
```

Tests: `validation-suite/test-2026/global_element_dof_apply1` (`-yes`,
= Professional), `_apply2` (`-no`, = Professional nodal stresses),
`_apply3` (`-only`: node sigyy 0, `post_element_force` from the
integration points 3.2967), `_apply_steps1` (`-yes`: 10 steps under a
constant load = 1 step, = Professional), `_apply_plastic1` (`-yes`,
von Mises cantilever = Professional).

## Differences with the Professional version

- `-only`: the Professional 02-08-2026 stops with "Program error detected
  for data item: element_intpnt_dof"; the GNU follows the manual
  (DIVERGENCES `GEDA-ONLY`, class D).
- `post_element_force` with `-no` = the Professional (C93, 2026-11-27):
  the integration-point stresses are kept for the section, the result is
  the `-yes` one.
- With plasticity `-no` does not converge with the step size in either
  program (quad4 cantilever, von Mises: section shear -0.071 / -0.094 /
  -0.103 / -0.082 in the GNU and -0.060 / -0.077 / -0.079 / -0.056 in the
  Professional at 5 / 10 / 20 / 50 steps, against -0.179 with `-yes`,
  where both programs agree). Part of `C136-GEDA-NO-NODAL`.
- The projection to the nodes with `-no` differs (DIVERGENCES
  `C136-GEDA-NO-NODAL`, class A): the Professional uses the lumped
  projection sum(N w sigma) / sum(N w), the GNU the `-yes` output
  recovery. Both drift with the steps (above): limit disz -0.0200737
  (GNU) and -0.0199184 (Professional) against -0.0193006 with `-yes`.
  After one step from a zero state the displacements are the same and only
  the printed nodal stresses differ.
- The `.dbs` record name is `options_element_dof`.
