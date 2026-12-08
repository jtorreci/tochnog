# linear_solver_interface — developer

## Where

- `so_linear.h`: `class LinearSolver`, `enum LinearSolverKind`,
  `linear_solver_create()`, and the prototype of
  `solve_pardiso_memory_guard()` (so.cc, no longer static).
- `so_linear.cc`: the backends `BandLuSolver` (dgbsv),
  `SparseListSolver` -> `SuperLuSolver` (columns) / `PetscSolver` (rows),
  `BicgSolver` (calls `solve_iterative_bicg()`, so_bicg.cc).
- `so.cc` `solve()`: selects the kind from the solver flags, numbers the
  dofs, assembles through the interface, runs the fallback chain, DEV-B,
  eigen and the write-back. Makefile: object `so_linear`.

## Interface

| method | meaning |
|---|---|
| `kind()`, `name()` | `LinearSolverKind`, display name |
| `assembled()` | 1: the system is handed over with `add()` / `add_node_diagonal()`; 0: the backend reads the element matrices itself (Bi-CG) |
| `cuthill_mckee()` | 1: Cuthill-McKee numbering of the solver dofs (front from the highest node); 0: node order (Bi-CG) |
| `setup( n, band )` | storage for n equations, band width `band` |
| `add( il, jl, val )` | one element-matrix entry, local numbering, in element / entry / mpc-tie-target order |
| `add_node_diagonal( il, has_lhside, lhside, eps, zero_diagonal )` | once per solver dof after the elements: adds NODE_LHSIDE, replaces a diagonal below `eps` (EPS_MAT) by `zero_diagonal` (C145: the time increment) and returns 1 then; `solve()` marks the dof (`solve_zero_diagonal_mark`) |
| `solve( b )` | in place: `b` (= `solve_b`) holds the right-hand side and receives the solution; 1 = solved |

## Bit-identity (2026-12-07)

Each backend is the former inline branch of `solve()`: same storage (band
layout `(jl)*ldmat + kl+ku+il-jl`; SuperLU column lists in insertion
order, zero element entries skipped, the diagonal slot created by the
node loop; compressed columns packed in list order), same messages and
exits (`number of equations/size of matrix=`, `check_solver` warnings,
`Error with Lapack band solver.`), same allocation points (the retry
memory budgets read VmSize: the SuperLU lists of a failed
`-matrix_pardiso` stay allocated until the end of `solve()`, as before).
The eigen band matrices (`matlin`, `matss`) are filled in `solve()` next
to `add()` / `add_node_diagonal()`.

Verification: suite 1722 OK; strict `.dbs` + log A/B of the whole corpus
(Pro test/other, sfnet, test-2014, test-2026; 2081 inputs) against the
pre-interface binary (cc517ec) at 1 and 4 threads on omen (see
SEGUIMIENTO).

## Fallback chain (unchanged, in `solve()`)

1. Assembled backend first (SuperLU / PETSc / band LU / CHOLMOD /
   UMFPACK).
2. `-matrix_pardiso`: a failed SuperLU factorization creates a second
   backend, the Bi-CG (`linear_fallback`), on the same (Cuthill-McKee)
   numbering, and sets `solve_pardiso_superlu_failed` for the rest of the
   run.
   `-matrix_cholmod` / `-matrix_umfpack` (2026-12-07, see
   `matrix_cholmod_umfpack`): a failed factorization (singular to working
   precision, out of memory) takes the same route and sets
   `solve_suitesparse_failed` (the Bi-CG for the rest of the run).
3. Bi-CG failure: `solve_superlu_retry()` (its own sorted CSC, memory
   guard), then `solve_band_retry()` (its own ordering, memory budget).
4. DEV-B displacement-primary: a second Bi-CG solve, no retry.

## Adding a backend

1. Add a `LinearSolverKind` and a class in `so_linear.cc`; return it from
   `linear_solver_create()`.
2. Map a solver type to it in the selection block of `solve()` (the
   `task==-MATRIX_...` tests) and in `linear_kind`.
3. A factorization that can be reused while the pattern does not change
   (analyze once, factorize per solve) keeps its state across calls in a
   static owned by the backend; the interface object is created per
   `solve()` call.

## Pending refactorings

- The retries (`solve_superlu_retry`, `solve_band_retry`) build their own
  matrices from the element matrices; they could become backends fed by
  a re-assembly through the interface (not bit-identical: the retry
  SuperLU sorts its columns).
- The solver flags (`bicg_solver`, `superlu_solver`, `band_solver`,
  `petsc_solver`) remain for the selection and the DEV-B gate.
- `so_petsc.c` uses the PETSc 2.x SLES API and is not in the makefile.
