# bicg_zero_diagonal

How the iterative Bi-CG solver treats a solver equation without stiffness.

**Status:** complete

## Description

A solver equation can have no stiffness: a node shared only by partially
deleted elements (`control_mesh_delete_geometry` with a delete factor between 0
and 1) has a zero diagonal while its right-hand side still holds the frozen
released load. For such an equation the iterative solver replaces the diagonal
by the value the direct solvers use: the time increment of the current step
(`dtime`), or `EPS_MAT` when `dtime` does not exceed `EPS_MAT`.

`solve()` in `so.cc` computes the replacement once per solve. The Bi-CG solve
in `so_bicg.cc` reads it through `solve_zero_diagonal_value()`; both the
diagonal preconditioner and the operator apply it
(`bicg_zero_diagonal_row()`): the row of the matrix-vector product is given the
replacement diagonal, and the preconditioner entry is taken from it. A row is
treated this way when its assembled diagonal is below `EPS_P` (1e-10) in
absolute value (`solve_iterative_bicg_sys()` and the assembled CSR path
`bicg_csr_sys()`). The result is that the iterative solve converges on the
dof, like the direct solvers, instead of breaking down and falling back to
SuperLU.

Nothing has to be switched on: the fix belongs to every solve with
`solver -matrix_iterative_bicg`, the default solver of this program.

## Syntax

None. This is not an input record: there is no keyword and no value to give.
The replacement diagonal applies to every solve with the iterative Bi-CG
solver:

```
solver -matrix_iterative_bicg
```

## Parameters

`bicg_zero_diagonal` has no parameters. Its behaviour is set by the solver and
the time step:

| Input | Effect |
|---|---|
| `solver -matrix_iterative_bicg` (default) | The replacement diagonal is used in the preconditioner and the operator. |
| direct solvers (`solver -matrix_pardiso`, `-matrix_superlu`, `-matrix_cholmod`, `-matrix_umfpack`) | Their own regularisation of a diagonal below `EPS_MAT`, with the same replacement value (`solve()` in `so.cc`). |
| time increment of the step | The replacement diagonal: `dtime`, or `EPS_MAT` when `dtime <= EPS_MAT`. |
| `solver -diagonal` | Not affected: that solver assembles no matrix and uses the lumped `node_lhside` (`elem.cc`). |

## Example

One `-quad4` element with gravity, partially deleted by a
`control_mesh_delete_geometry` with a delete factor between 0 and 1. The
element matrix is zeroed and the frozen gravity load remains on the nodal
equations, so every free dof has no stiffness, and the step is solved with the
iterative Bi-CG solver:

```tochnog
echo -no
number_of_space_dimensions 2
materi_velocity
materi_displacement
materi_stress
end_initia
solver -matrix_iterative_bicg
node 1 0 0
node 2 1 0
node 3 1 1
node 4 0 1
element 1 -quad4 1 2 3 4
group_type 0 -materi
group_materi_memory 0 -total_linear
group_materi_elasti_young 0 1000.
group_materi_elasti_poisson 0 0.3
group_materi_density 0 2.
force_gravity 0 -10.
geometry_line 1 0. 0. 1. 0. 0.01
geometry_line 2 0. 0. 0. 1. 0.01
bounda_dof 0 -geometry_line 1 -vely
bounda_dof 1 -geometry_line 2 -velx
geometry_quadrilateral 7 -0.01 -0.01 1.01 -0.01 1.01 1.01 -0.01 1.01 0.001
control_timestep 0 0.1 0.4
control_mesh_delete_geometry 0 -geometry_quadrilateral 7
control_mesh_delete_geometry_method 0 -any
control_mesh_delete_geometry_factor 0 0.2 0.6
control_mesh_delete_geometry_direct 0 -no
end_data
```

The run exits with status 0 and prints no
`Warning: iterative solver breakdown, system solved with the direct SuperLU`
line: every solve converges with the iterative solver.

## Notes

- The threshold `EPS_P` (1e-10) is compared in absolute value with the
  assembled diagonal of the equation: the element matrix diagonal plus the
  nodal `node_lhside` diagonal.
- The replacement value depends only on the time increment of the step, so it
  is the same for every regularised row of a solve.
- The dof itself is updated by the regularised solve; the rules for the first
  iterations of a step with a stiffless dof belong to `solve()` in `so.cc`.

## Differences with the Professional version

None known.

## See also

- [solver](solver.md)
- [solver_bicg_csr_operator](solver_bicg_csr_operator.md)
- [control_mesh_delete_geometry_stop](control_mesh_delete_geometry_stop.md)
