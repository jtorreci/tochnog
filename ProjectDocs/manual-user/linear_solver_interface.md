# linear_solver_interface

The internal interface through which the program hands a linear system to a solver backend.

**Status:** GNU extension

## Description

Every system of a time step is solved through one interface of the GNU source, and the solver type records
select the backend behind it. The interface is internal: it has no record of its own, and an input file
changes nothing because of it. The records that select a backend are `solver`, `options_solver` and
`control_options_solver` (alias `control_solver`); see [solver](solver.md).

The interface is declared in `so_linear.h`: the class `LinearSolver` with the kinds of `LinearSolverKind`,
and the function `linear_solver_create()`. The backends are implemented in `so_linear.cc`. `solve()` in
`so.cc` numbers the free equations, builds the system, calls the backend, and keeps the fallbacks between the
backends.

A backend declares two properties of its storage:

- `assembled()`: when it returns 1, `solve()` hands over every entry of the element matrices with `add()` and
  then, once per free equation, the nodal diagonal `node_lhside` with `add_node_diagonal()`. When it returns 0,
  the backend reads the element matrices itself; only the iterative Bi-CG does that.
- `cuthill_mckee()`: when it returns 1, the equations are numbered in a Cuthill-McKee ordering of the nodes to
  keep the band and the fill-in small. The Bi-CG keeps the node numbering. The band LU retry after a Bi-CG
  failure builds its own ordering (`solve_band_retry()` in `so.cc`).

| Backend | Kind | Solver types | Storage |
|---|---|---|---|
| `BicgSolver` | `LINEAR_SOLVER_BICG` | `-matrix_iterative_bicg` | Element-by-element product or assembled rows (`so_bicg.cc`, `solve_iterative_bicg()`) |
| `BandLuSolver` | `LINEAR_SOLVER_BAND` | `-matrix_lapack`, eigen route | Band storage for LAPACK `dgbsv` |
| `SuperLuSolver` | `LINEAR_SOLVER_SUPERLU` | `-matrix_superlu`, `-matrix_pardiso` | Compressed columns (SuperLU) |
| `PetscSolver` | `LINEAR_SOLVER_PETSC` | `-matrix_iterative_petsc` | Row lists (PETSc KSP) |
| `SuiteSparseSolver` | `LINEAR_SOLVER_CHOLMOD`, `LINEAR_SOLVER_UMFPACK` | `-matrix_cholmod`, `-matrix_umfpack` | Compressed columns with sorted rows |
| `AmgclSolver` | `LINEAR_SOLVER_AMGCL` | `-matrix_amgcl` | Compressed rows |
| `MklPardisoSolver` | `LINEAR_SOLVER_MKL_PARDISO` | `-matrix_pardiso` in a private build | Compressed rows |

The fallbacks stay in `solve()` in `so.cc`, not in the backends. A failed iterative solve is retried with
SuperLU (`solve_superlu_retry()`) and then with the band LU (`solve_band_retry()`). A failed SuperLU
factorization of `-matrix_pardiso` continues with the iterative Bi-CG, and so does a failed CHOLMOD, UMFPACK,
AMGCL or oneMKL PARDISO solve. The state of the backends and of the fallbacks lives in `SolverState` in
`solver_state.h`.

## Syntax

The interface has no record of its own. A backend is chosen with the solver type:

```
solver <solver_type>
control_solver <index> <solver_type>
options_solver <solver_type>
```

The values are the solver types of [solver](solver.md): `-matrix_iterative_bicg` (default), `-matrix_superlu`,
`-matrix_pardiso`, `-matrix_lapack`, `-matrix_cholmod`, `-matrix_umfpack`, `-matrix_amgcl`,
`-matrix_iterative_petsc`, `-diagonal` and `-none`. Different control indices may select different backends in
the same run.

## Parameters

None.

## Example

```tochnog
(
One quad4 bar, two control indices: the first solves with the
iterative Bi-CG, the second with the LAPACK band LU.
)
echo -no
number_of_space_dimensions 2
materi_velocity
materi_displacement
materi_stress
materi_strain_elasti
end_initia
control_timestep 0 1 1
control_timestep 1 1 1
control_solver 0 -matrix_iterative_bicg
control_solver 1 -matrix_lapack
print_solver -yes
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
bounda_time 2 0 0 2 0.02
post_point 0 0.5 0.5
check_combination -no
end_data
```

The output shows the iterative solver of control index 0 (`iterative solver: assembled CSR operator, rows 2
nonzeros 4`) and the band LU of control index 1 (`Solving using Lapack Band Solver ...`). The run exits with
code 0.

## Notes

The band LU prints `Solving using Lapack Band Solver ...` and the number of equations at every solve; the
eigen route uses the same backend. The iterative solver prints its operator line and its iterations only with
`print_solver -yes`; see [solver_bicg_csr_operator](solver_bicg_csr_operator.md).

The backends keep their state from one solve to the next while the run lasts. A CHOLMOD rejection, the
singularity flag of the SuiteSparse solvers, the SuperLU failure flag of `-matrix_pardiso` and the failure
flags of AMGCL and oneMKL PARDISO therefore hold for the rest of the run.

## Differences with the Professional version

- The default solver of the GNU is the iterative Bi-CG/CG; the Professional default is the direct PARDISO
  solver. A failed iterative solve is retried with a direct factorization in the GNU. Ids: `SOLVER-DEFAULT`
  and `C77`, see [DIVERGENCES-PROFESSIONAL.md](../DIVERGENCES-PROFESSIONAL.md).
- The GNU has backends that the Professional does not accept: the SuiteSparse types (id `SOLVER-SUITESPARSE`)
  and AMGCL (id `SOLVER-AMGCL`); the legacy PETSc type is accepted by the GNU input reader but not built (id
  `SOLVER-PETSC`); see [DIVERGENCES-PROFESSIONAL.md](../DIVERGENCES-PROFESSIONAL.md).

## See also

- [solver](solver.md)
- [matrix_pardiso](matrix_pardiso.md)
- [matrix_cholmod_umfpack](matrix_cholmod_umfpack.md)
- [matrix_amgcl](matrix_amgcl.md)
- [solver_bicg_csr_operator](solver_bicg_csr_operator.md)
- [solver_bicg_band_width](solver_bicg_band_width.md)
- [solver_build_selection](solver_build_selection.md)

## History

- The linear solvers were moved behind one interface on 2026-12-07. Inputs, results and messages did not
  change: each backend keeps the storage, the entry order and the messages of its previous branch in
  `so.cc`.
