# linear_solver_interface

## Description

Internal restructuring of the linear solvers (2026-12-07). Every solver of
a calculation (the iterative Bi-CG, the direct SuperLU, the direct band LU
and PETSc when it is compiled in) now sits behind one common interface in
the GNU source. Nothing changes for an input file: the same records select
the same solver, the results are identical digit for digit, and the log
shows the same messages.

The change prepares new solvers (direct sparse Cholesky, multigrid
preconditioned iterative solvers) that will be selectable with the same
records.

## Usage

The solver is chosen as before:

```
solver -matrix_superlu                  (whole calculation)
control_solver 0 -matrix_lapack         (time steps of control index 0)
```

| type | solver |
|---|---|
| `-matrix_iterative_bicg` (default) | iterative Bi-CG (CG for a symmetric system) |
| `-matrix_superlu` | direct sparse LU (SuperLU) |
| `-matrix_pardiso` | not compiled in the GNU: direct SuperLU, Bi-CG if SuperLU fails |
| `-matrix_lapack` | direct band LU (LAPACK) |
| `-matrix_iterative_petsc` | PETSc, only in a build with PETSc |

When the Bi-CG fails, the system is solved again with SuperLU and then
with the band LU, as before (see [solver](solver.md)).

## Example

```
control_timestep 0 1 1
control_solver 0 -matrix_lapack
```

Test: `validation-suite/test-2026/matrix_lapack1` (band LU, analytic bar
displacements 2 / 4 / 6).

## Differences with the Professional version

None: input syntax and results unchanged. The Professional solves
`-matrix_pardiso` with PARDISO, the GNU with SuperLU (see
[matrix_pardiso](matrix_pardiso.md)).
