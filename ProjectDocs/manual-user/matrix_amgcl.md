# matrix_amgcl

## Description

Solver type `-matrix_amgcl` (GNU extension, 2026-12-08): an iterative
solver from the AMGCL library. It runs BiCGStab, preconditioned with
smoothed aggregation algebraic multigrid (SPAI-0 smoother), on the
assembled matrix.

Algebraic multigrid makes the number of iterations nearly independent of
the mesh size. It suits large models, mainly 3D ones. There, a direct
solver (SuperLU, CHOLMOD, UMFPACK) runs out of memory, and the default
Bi-CG needs many iterations.

The iterations stop at a relative residual of 1e-10, with at most 1000
iterations. That is tighter than the default Bi-CG (1e-7). If a solve
does not converge, or the multigrid setup fails (for example on a zero
diagonal), the calculation warns once and continues with the Bi-CG for
the rest of the run:

```
Warning: -matrix_amgcl: no convergence (relative residual ... after ... iterations)
  solving with the iterative Bi-CG solver for the rest of the calculation
```

## Usage

```
solver -matrix_amgcl                    (whole calculation)
control_solver 0 -matrix_amgcl          (time steps of control index 0)
```

Also as `options_solver`, and through the environment variable
`TOCHNOG_OPTIONS_SOLVER=matrix_amgcl` when the input has no
`options_solver`.

Only in a build with AMGCL (`scripts/fetch_amgcl.sh`, then `TN_SOLVERS`
`auto` or a list with `amgcl`, or `build/tochnog-full`; see
`solver_build_selection`). In other builds the input stops with:

```
Error: -matrix_amgcl is not compiled in this binary: run scripts/fetch_amgcl.sh and build with TN_SOLVERS=auto or a list with amgcl (scripts/build_safe.sh), or use build/tochnog-full.
```

## Parameters

None in the input. The tolerance (1e-10 relative) and the iteration limit
(1000) are fixed in the code.

## Example

```
control_solver 0 -matrix_amgcl
```

Tests: `validation-suite/test-2026/matrix_amgcl1.dat` is an analytic
bar. `matrix_amgcl_unsymmetric1.dat` is the non-symmetric
velocity-stress system of `mesh_activate_gravity_time1`, checked against
the Professional targets.

## Differences with the Professional version

The Professional has no AMGCL solver type (its manual 6.1047 lists bicg,
petsc, superlu and pardiso). This is a GNU extension; the default solver
is unchanged.
