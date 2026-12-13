# matrix_cholmod_umfpack

## Description

Two direct sparse solvers from SuiteSparse (GNU extension, 2026-12-07):

- `-matrix_cholmod`: CHOLMOD sparse Cholesky. For symmetric positive
  definite systems (linear elasticity with a displacement formulation,
  heat conduction). When the assembled system is not symmetric, or the
  factorization meets a non-positive pivot, the calculation warns once
  and continues with UMFPACK.
- `-matrix_umfpack`: UMFPACK sparse LU, for any non-singular system.

A system that is singular to working precision (reciprocal condition
estimate below the machine epsilon, about 2.2e-16), typically a model
with an unsupported rigid body mode, is not solved directly: the
calculation warns once and continues with the iterative Bi-CG (the
default solver), which solves such consistent singular systems. A direct
solution of that system would carry an arbitrary, large rigid body
component that spoils the stresses.

Both are exact (direct) solvers: no iteration tolerance, no convergence
failure. They compute the fill-reducing ordering once and reuse it while
the mesh connectivity of the solved equations does not change, so every
later time step or equilibrium iteration only refactorizes the numbers.

Use them when the iterative Bi-CG (default) is slow or does not converge
(badly conditioned models, stiff interfaces) and the model is small or
medium: a direct solver stores the factor, which grows fast in 3D.

## Usage

```
solver -matrix_cholmod                  (whole calculation)
control_solver 0 -matrix_umfpack        (time steps of control index 0)
```

Also as `options_solver` and through the environment variable
`TOCHNOG_OPTIONS_SOLVER=matrix_cholmod` (when the input has no
`options_solver`).

The types exist only in a GNU build with SuiteSparse (see the developer
manual: `scripts/build_suitesparse.sh`). Without it the calculation stops:

```
Error: -matrix_cholmod and -matrix_umfpack are not compiled in this binary: run scripts/build_suitesparse.sh and build with TN_SOLVERS=auto or a list with suitesparse (scripts/build_safe.sh), or use build/tochnog-full.
```

Messages:

```
Solving with CHOLMOD (SuiteSparse sparse Cholesky)
Warning: -matrix_cholmod: the matrix is not symmetric
  solving with UMFPACK (sparse LU) for the rest of the calculation
Warning: -matrix_umfpack: the matrix is singular to working precision (reciprocal condition 1.58e-32)
  solving with the iterative Bi-CG solver for the rest of the calculation
```

(`-matrix_cholmod` prints the same singular warning with its own name;
an out-of-memory or other CHOLMOD / UMFPACK failure also continues with
the Bi-CG after one warning line.)

Note: the GNU solves the stresses together with the velocities in many
mechanical models (mixed velocity-stress system), and that system is not
symmetric: `-matrix_cholmod` then runs UMFPACK. Measured on the
validation inputs: see the developer manual.

## Example

```
control_timestep 0 0.1 1
control_solver 0 -matrix_cholmod
```

Tests: `validation-suite/test-2026/matrix_cholmod1` (analytic bar, ten
steps), `matrix_umfpack1`, `matrix_cholmod_unsymmetric1` (non-symmetric
system, UMFPACK after one warning, Professional targets),
`matrix_umfpack_singular1` (rigid body mode in y: one warning, Bi-CG,
same stresses as the default solver).

## Differences with the Professional version

GNU extension: the Professional does not accept these types (it offers
PARDISO). On the validation inputs the results equal the default
solver and SuperLU up to round-off, except a few models that are
sensitive to the solver itself (ill-conditioned or path-dependent: there
SuperLU differs from the default by the same amount).

## Performance

Measured on 2D and 3D validation models (one thread): CHOLMOD is the
fastest solver on symmetric systems (about 30 % faster than the Bi-CG on
a large 2D model, at 15 % more memory); on the non-symmetric
velocity-stress systems it runs UMFPACK, as fast as SuperLU. On large 3D
models the factor outgrows the memory of a direct solver: keep the
default Bi-CG there.
