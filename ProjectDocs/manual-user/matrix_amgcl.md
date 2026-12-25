# matrix_amgcl

Solver type `-matrix_amgcl`: an iterative solver preconditioned by algebraic multigrid.

**Status:** GNU extension

## Description

`-matrix_amgcl` is a value of the solver type of `solver`, `options_solver` and `control_options_solver`
(alias `control_solver`). The backend is `AmgclSolver` in `so_linear.cc`. It assembles the system in
compressed sparse rows and solves it with the BiCGStab method of the AMGCL library, preconditioned by a
smoothed aggregation algebraic multigrid with an SPAI-0 smoother. The backend runs in one thread and uses no
Boost.

The solve stops at a relative residual of 1e-10 (`AMGCL_TOL`) or after 1000 iterations (`AMGCL_MAXITER` in
`so_linear.cc`); both limits are fixed in the code. When a solve does not reach the tolerance, or when the
multigrid setup fails (a zero diagonal, for example), the program prints one warning and continues the
calculation with the iterative Bi-CG for the rest of the run.

Algebraic multigrid keeps the number of iterations nearly independent of the mesh size. The type suits large
models, mainly 3D, where a direct factorization runs out of memory and the default Bi-CG needs many
iterations.

The type exists only in a binary built with AMGCL; see
[solver_build_selection](solver_build_selection.md) and the message under Notes.

## Syntax

```
solver -matrix_amgcl
control_solver <index> -matrix_amgcl
options_solver -matrix_amgcl
```

The three records accept the value alike; [solver](solver.md) gives their precedence. The environment
variable `TOCHNOG_OPTIONS_SOLVER=matrix_amgcl` sets `options_solver` when the input has no `options_solver`
record.

## Parameters

None.

## Example

```tochnog
(
One quad4 bar under a moving top edge, one time step, with the
AMGCL solver type.
)
echo -no
number_of_space_dimensions 2
materi_velocity
materi_displacement
materi_stress
materi_strain_elasti
end_initia
solver -matrix_amgcl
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

The output shows `Solving with AMGCL (BiCGStab, smoothed aggregation algebraic multigrid)` and the run exits
with code 0.

## Notes

The first AMGCL solve of a run prints the line quoted above once. A failed solve prints a warning and continues
with the Bi-CG from the next solve on:

```
Warning: -matrix_amgcl: no convergence (relative residual ... after ... iterations)
  solving with the iterative Bi-CG solver for the rest of the calculation
```

A failed multigrid setup prints `Warning: -matrix_amgcl: the setup failed (<text>)` and the same second line.

In a binary without AMGCL the run stops with

```
Error: -matrix_amgcl is not compiled in this binary: run scripts/fetch_amgcl.sh and build with TN_SOLVERS=auto or a list with amgcl (scripts/build_safe.sh), or use build/tochnog-full.
```

## Differences with the Professional version

- The Professional does not accept the type: its solver types are the iterative, PETSc, SuperLU and PARDISO
  types. `-matrix_amgcl` is a GNU extension and leaves the default solver of the GNU unchanged. Id:
  `SOLVER-AMGCL`, see [DIVERGENCES-PROFESSIONAL.md](../DIVERGENCES-PROFESSIONAL.md).

## See also

- [solver](solver.md)
- [solver_build_selection](solver_build_selection.md)
- [matrix_cholmod_umfpack](matrix_cholmod_umfpack.md)
- [linear_solver_interface](linear_solver_interface.md)

## History

- The AMGCL solver type was added on 2026-12-08 (F6), with the tolerance 1e-10 and the iteration limit
  1000.
