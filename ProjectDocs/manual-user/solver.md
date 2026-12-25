# solver

Sets the linear solver type of the whole calculation.

**Status:** complete

## Description

`solver` is a plain record: it takes no index and holds one solver type. It applies to every time step of
every control index.

The program reads the solver type of a time step in this order, and the last record that exists wins: the
built-in default `-matrix_iterative_bicg`, then `options_solver`, then `control_options_solver` (alias
`control_solver`) at the control index of the running step, then `solver`. A `solver` record therefore
replaces every `control_solver` record of the input.

The default solver is iterative. It is a diagonal-preconditioned conjugate gradient method (CG) when the
assembled system measures symmetric and a diagonal-preconditioned biconjugate gradient method (Bi-CG)
otherwise. The symmetry is measured on the assembled element matrices at every solve, in `so_bicg.cc`
(`solve_iterative_bicg_symmetric()`); no record selects between CG and Bi-CG.

Use the record to give the whole calculation one solver, for example a direct solver, without a
`control_solver` record at every control index.

## Syntax

```
solver <solver_type>
```

`solver_type` is one name of the value table, written with a leading minus sign. `options_solver` and
`control_solver <index>` take the same values.

## Parameters

| Parameter | Meaning |
|---|---|
| `solver_type` | Solver of the whole calculation. One integer value. Default `-matrix_iterative_bicg`. |

| Value | Solver |
|---|---|
| `-matrix_iterative_bicg` | Default. Iterative solver on the complete system of the free equations: diagonal-preconditioned CG on a symmetric system, diagonal-preconditioned Bi-CG otherwise. It works on the assembled matrix in compressed sparse rows (`so_bicg.cc`, `solve_iterative_bicg()`). |
| `-matrix_superlu` | Direct sparse LU factorization with SuperLU (`so_suplu.c`, `solve_superlu()`), on the assembled matrix in compressed columns. Needs a build with SuperLU; otherwise the run stops. |
| `-matrix_pardiso` | PARDISO, which is not compiled in: in a standard build the program solves with SuperLU and falls back to the iterative Bi-CG when the factorization fails. See [matrix_pardiso](matrix_pardiso.md). |
| `-matrix_lapack` | Direct band LU with the LAPACK routine `dgbsv`, in band storage with a Cuthill-McKee node ordering. See [solver_bicg_band_width](solver_bicg_band_width.md). |
| `-matrix_cholmod` | Direct sparse Cholesky with SuiteSparse CHOLMOD; UMFPACK when the system is not symmetric positive definite. Needs a build with SuiteSparse. See [matrix_cholmod_umfpack](matrix_cholmod_umfpack.md). |
| `-matrix_umfpack` | Direct sparse LU with SuiteSparse UMFPACK. Needs a build with SuiteSparse. See [matrix_cholmod_umfpack](matrix_cholmod_umfpack.md). |
| `-matrix_amgcl` | BiCGStab preconditioned with smoothed aggregation algebraic multigrid (AMGCL). Needs a build with AMGCL. See [matrix_amgcl](matrix_amgcl.md). |
| `-matrix_iterative_petsc` | PETSc Krylov solver. The value is accepted by the input reader, but the PETSc path is not built: the run stops with `Error: set PETSC_USE to 1 in tnpetsc.h`. |
| `-matrix_superlu_dist`, `-matrix_superlu_mt` | Distributed and multithreaded SuperLU. The values are accepted, but the build has no such path: the run stops with `Error: set SUPERLU_DIST_USE to 1 in tnsuplu.h and recompile.` (or `SUPERLU_MT_USE`). |
| `-diagonal` | Only the diagonal of the system is used: each free dof is updated from its own diagonal term and right-hand side, which gives an explicit-like update (`dof.cc`). No system is assembled or solved. |
| `-none` | Matrices and right-hand sides are set up and no equation is solved (`top.cc`, `elem.cc`). |

## Example

```tochnog
(
One quad4 bar under a moving top edge, one time step.
The control record asks for the iterative solver, the global
record for SuperLU: the global record wins.
)
echo -no
number_of_space_dimensions 2
materi_velocity
materi_displacement
materi_stress
materi_strain_elasti
end_initia
control_solver 0 -matrix_iterative_bicg
solver -matrix_superlu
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

The output shows the SuperLU solve (`Solution Found`), not the iterative solver: the `solver` record
overruled `control_solver`. The run exits with code 0.

## Notes

The iterative stop and the direct retry of the default solver.

- The iterative solver works on the free equations in the diagonal scaling `p_i = 1 / sqrt(|A_ii|)`. It stops
  when the squared scaled residual of the iterate is below `bicg_error` times its initial value, that is when
  the relative residual is below `sqrt(bicg_error)`. The record `solver_bicg_error <error>` (double, one
  value, no index, default 1e-14, relative residual 1e-7) sets that factor. The per-control record
  `control_options_solver_bicg_error <index> <error>` (alias `control_solver_bicg_error`) is read first and
  `solver_bicg_error` overwrites it.
- `options_solver_bicg_error_minimum <value>` and `control_options_solver_bicg_error_minimum <index> <value>`
  (double, the per-control record overwrites the global one) add an absolute floor on the squared scaled
  residual. Without these records there is no floor.
- When the energy-consistent tie elimination of a multi-point constraint is active on a system of at most
  1000 equations and none of the records above is present, the defaults of the solver are 1e-24 and 1e-26.
- The iteration limit is 10 times the number of equations. The iteration also stops at the round-off level:
  when the scaled residual falls below 100 machine epsilons times the largest matrix norm seen times the
  norm of the iterate. The iteration breaks down when a scalar product of the method becomes zero relative to
  the vectors of that product: `|d^T A d| < 1e-14 |r|^2` for CG, `|r1.r2| < 1e-14 |r1| |r2|` or
  `|d2.Ad1| < 1e-14 |d2| |Ad1|` for Bi-CG.
- An iterate from a round-off or breakdown stop is kept when its true relative residual `|b - A x| / |b|` is
  at most 1e-6. Otherwise the solve failed: `solve()` in `so.cc` retries the same system with SuperLU
  (`solve_superlu_retry()`), then with the LAPACK band LU (`solve_band_retry()`) within a memory budget. A
  rescued breakdown prints one line per solve, `Warning: iterative solver breakdown, system solved with the
  direct SuperLU` or `... with the direct band LU`. When neither retry solves the system, the run stops with
  `Error with Lapack direct solver.`, or with `Error: the direct band LU retry does not fit in memory.` when
  the band matrix exceeds the budget.
- `solver_bicg_stop <switch>` (integer, one value, no index, default `-yes`): with `-no` a breakdown or a
  non-convergence does not stop the calculation and does not retry; the program keeps the current iterate,
  prints a warning and continues. The precedence is `solver_bicg_stop`, then `control_solver_bicg_stop` at
  index 0, then `control_solver_bicg_stop` at the index of the running step.
- `solver_matrix_symmetric <switch>` (integer, default `-no`) is described in
  [solver_matrix_symmetric](solver_matrix_symmetric.md). The measured symmetry decides between CG and Bi-CG in
  either case; `-yes` on a measured non-symmetric system prints a warning and keeps the assembled matrix.
- The following records are stored and never read, so they have no effect: `solver_bicg_restart`,
  `solver_matrix_save`, `solver_pardiso_ordering`, `solver_pardiso_out_of_core`, `solver_pardiso_processors`,
  `solver_pardiso_processors_maximum`, and `control_solver_bicg_restart`, `control_solver_matrix_save`,
  `control_solver_pardiso_ordering`, `control_solver_pardiso_out_of_core`. The GNU iterative solver has no
  restart mechanism and PARDISO is not compiled in.
- The environment variable `TOCHNOG_OPTIONS_SOLVER=<name>`, for example `TOCHNOG_OPTIONS_SOLVER=matrix_superlu`
  without the minus sign, is stored as `options_solver` when the input has no `options_solver` record
  (`set_environment()` in `miscel.cc`).
- `print_solver -yes` prints the iterations and the error of the iterative solver, and the operator line of
  [solver_bicg_csr_operator](solver_bicg_csr_operator.md). `check_solver <eps>` makes the direct band LU warn
  about diagonal terms below `<eps>` (see [check_solver](check_solver.md)).

## Differences with the Professional version

- The default solver of the GNU is the iterative Bi-CG/CG; the Professional default is the direct PARDISO
  solver. A direct solver does not scale to large 3D models, so the GNU keeps the iterative default and
  solves `-matrix_pardiso` with SuperLU. Id: `SOLVER-DEFAULT`, see
  [DIVERGENCES-PROFESSIONAL.md](../DIVERGENCES-PROFESSIONAL.md).
- The GNU iterative solver stops on a relative residual and on an explicit absolute floor only when the user
  gives one; the iterative solver of the Professional stops on an absolute convergence floor. A failed
  iterative solve is retried with a direct factorization in the GNU. Id: `C77`, see
  [DIVERGENCES-PROFESSIONAL.md](../DIVERGENCES-PROFESSIONAL.md).
- `solver_matrix_symmetric -yes` on a system that measures non-symmetric: the GNU keeps the assembled matrix
  and runs Bi-CG, the Professional symmetrizes the matrix. Id: `K24`, see
  [DIVERGENCES-PROFESSIONAL.md](../DIVERGENCES-PROFESSIONAL.md).
- `control_solver_bicg_stop`: the GNU reads the record at the index of the running time step, the
  Professional reads only index 0 for every step. Id: `C13`, see
  [DIVERGENCES-PROFESSIONAL.md](../DIVERGENCES-PROFESSIONAL.md).
- PETSc: the GNU input reader accepts the legacy PETSc solver type and its options records, and the solve
  stops because the PETSc path is not built. The Professional has no PETSc path. Id: `SOLVER-PETSC`, see
  [DIVERGENCES-PROFESSIONAL.md](../DIVERGENCES-PROFESSIONAL.md).
- The GNU solver types `-matrix_cholmod` and `-matrix_umfpack` (id `SOLVER-SUITESPARSE`) and `-matrix_amgcl`
  (id `SOLVER-AMGCL`) are not accepted by the Professional; see
  [DIVERGENCES-PROFESSIONAL.md](../DIVERGENCES-PROFESSIONAL.md).

## See also

- [matrix_pardiso](matrix_pardiso.md)
- [matrix_cholmod_umfpack](matrix_cholmod_umfpack.md)
- [matrix_amgcl](matrix_amgcl.md)
- [solver_matrix_symmetric](solver_matrix_symmetric.md)
- [solver_bicg_csr_operator](solver_bicg_csr_operator.md)
- [solver_bicg_band_width](solver_bicg_band_width.md)
- [linear_solver_interface](linear_solver_interface.md)
- [solver_build_selection](solver_build_selection.md)

## History

- The `solver` record and the `solver_*` family were added as the global counterparts of the
  `control_solver_*` records.
- The route `-matrix_superlu` runs the direct sparse LU; two crashes of the first and of the second solve of
  larger models were fixed (2026-09-04, F4 T9 2026-10-10).
- Since 2026-10-10 (F4 T9) `-matrix_pardiso` is solved with SuperLU and falls back to the iterative Bi-CG;
  before it ran the Bi-CG directly. The iterative solver works on an assembled CSR operator since that day.
- Since 2026-10-15 (C77) the stop of the iterative solver is relative and a failed iterative solve is
  retried with a direct factorization.
- The `solver_pardiso_*`, `solver_bicg_restart` and `solver_matrix_save` records are accepted without
  effect; they are kept so that inputs of the Professional run.
