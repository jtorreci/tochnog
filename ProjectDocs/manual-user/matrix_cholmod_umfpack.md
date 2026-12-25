# matrix_cholmod_umfpack

Solver types `-matrix_cholmod` and `-matrix_umfpack`: the direct sparse solvers of SuiteSparse.

**Status:** GNU extension

## Description

Two values of the solver type of `solver`, `options_solver` and `control_options_solver` (alias
`control_solver`) select the direct sparse solvers of SuiteSparse; the backend is `SuiteSparseSolver` in
`so_linear.cc`.

- `-matrix_cholmod` uses CHOLMOD, a sparse Cholesky factorization. It needs a symmetric positive definite
  matrix. When the assembled system does not measure symmetric, or when the factorization finds a
  non-positive pivot, the program prints one warning and solves with UMFPACK for the rest of the run.
- `-matrix_umfpack` uses UMFPACK, a sparse LU factorization, which accepts any non-singular matrix.

Both are direct solvers: there is no iteration and no convergence tolerance. The program computes the
fill-reducing ordering and the symbolic analysis once and reuses them while the sparsity pattern of the
solved equations stays the same; every later solve only factorizes the numbers. The state is kept in
`SuiteSparseState` in `solver_state.h`.

A factorization whose reciprocal condition estimate is below the machine epsilon (about 2.2e-16) is singular
to working precision, for example a model with an unsupported rigid body mode. The solution is discarded: the
program prints one warning and continues with the iterative Bi-CG for the rest of the run. An out-of-memory
condition or another CHOLMOD or UMFPACK failure takes the same route.

Use a direct solver when the default Bi-CG is slow or does not converge (badly conditioned models, stiff
interfaces) and the model is small or medium. A direct solver stores a factor whose size grows quickly with
the number of equations, so on large 3D models it may exceed the memory of the machine.

## Syntax

```
solver -matrix_cholmod
solver -matrix_umfpack
control_solver <index> -matrix_cholmod
options_solver -matrix_umfpack
```

The records accept the two values alike; [solver](solver.md) gives their precedence. The environment variable
`TOCHNOG_OPTIONS_SOLVER=matrix_cholmod` (or `matrix_umfpack`) sets `options_solver` when the input has no
`options_solver` record.

## Parameters

None.

## Example

```tochnog
(
One quad4 bar under a moving top edge, one time step, with the
CHOLMOD solver type.
)
echo -no
number_of_space_dimensions 2
materi_velocity
materi_displacement
materi_stress
materi_strain_elasti
end_initia
solver -matrix_cholmod
node 1 0 0
node 2 1 0
node 3 0 1
node 4 1 1
element 1 -quad4 1 2 3 4
group_type 0 -materi
group_materi_memory 0 -total_linear
group_materi_elasti_young 0 1000.
group_materi_elasti_poisson 0 0.3
geometry_line 1 0 0 1 0 0.01
geometry_line 2 0 0 0 1 0.01
geometry_line 3 0 1 1 1 0.01
bounda_dof 0 -geometry_line 1 -vely
bounda_dof 1 -geometry_line 2 -velx
bounda_dof 2 -geometry_line 3 -vely
bounda_time 2 0 0 1 0.02
control_timestep 0 1 1
post_point 0 0.5 0.5
check_combination -no
end_data
```

The system of this model is symmetric and positive definite, so the output shows `Solving with CHOLMOD
(SuiteSparse sparse Cholesky)` and the run exits with code 0. With `solver -matrix_umfpack` the same input
prints `Solving with UMFPACK (SuiteSparse sparse LU)`.

## Notes

Each of the two types prints its banner once per run:

```
Solving with CHOLMOD (SuiteSparse sparse Cholesky)
Solving with UMFPACK (SuiteSparse sparse LU)
```

A CHOLMOD fallback prints

```
Warning: -matrix_cholmod: the matrix is not symmetric
  solving with UMFPACK (sparse LU) for the rest of the calculation
```

or `Warning: -matrix_cholmod: the matrix is not positive definite` with the same second line. A singular
factorization prints

```
Warning: -matrix_umfpack: the matrix is singular to working precision (reciprocal condition 1.58e-32)
  solving with the iterative Bi-CG solver for the rest of the calculation
```

(`-matrix_cholmod` prints the same warning with its own name). Out-of-memory and other CHOLMOD or UMFPACK
failures print one line that names the solver and the failed step, followed by the same Bi-CG line.

The symmetry test is the test of the iterative solver (`symmetric()` in `so_linear.cc`): two entries above
1e-10 whose relative difference exceeds 1e-8 make the matrix non-symmetric. Many mechanical models of the GNU
solve the velocities together with the stresses, which gives a non-symmetric system of the size of the model;
`-matrix_cholmod` then runs UMFPACK.

In a binary without SuiteSparse the run stops with

```
Error: -matrix_cholmod and -matrix_umfpack are not compiled in this binary: run scripts/build_suitesparse.sh and build with TN_SOLVERS=auto or a list with suitesparse (scripts/build_safe.sh), or use build/tochnog-full.
```

## Differences with the Professional version

- The Professional does not accept these solver types (it offers PARDISO among its types). Both are GNU
  extensions and leave the default solver of the GNU unchanged. Id: `SOLVER-SUITESPARSE`, see
  [DIVERGENCES-PROFESSIONAL.md](../DIVERGENCES-PROFESSIONAL.md).

## See also

- [solver](solver.md)
- [solver_build_selection](solver_build_selection.md)
- [matrix_amgcl](matrix_amgcl.md)
- [linear_solver_interface](linear_solver_interface.md)

## History

- The two SuiteSparse solver types were added on 2026-12-07 (F6), after the decision to take CHOLMOD and
  UMFPACK into the GNU solvers.
