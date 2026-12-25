# solver_memory

Memory behaviour of the default iterative solver: direct-solver workspaces are allocated only when the
fallback runs.

**Status:** complete

## Description

The default linear solver is the iterative Bi-CG/CG solver (`-matrix_iterative_bicg`, the default of
`options_solver` in `top.cc`). Its solve (`solve()` in `so.cc`) does not allocate a dense copy of the
system matrix and does not allocate the band matrix of the direct band LU fallback in advance.

The band matrix is built in `solve_band_retry()` (`so.cc`) only when the iterative solver breaks down and
the direct retry is needed. The retry orders the active nodes with a Cuthill-McKee front and keeps that
ordering when it gives a smaller exact band than the node numbering. Before the allocation the retry
checks that the matrix fits in the free memory; when it does not, it stops with an error instead of
exhausting memory.

A model therefore needs memory for the assembled element matrices and the iterative solver vectors, not
for a dense `n x n` matrix. The node values of the solve do not change; only a solve that uses the direct
retry can differ, at round-off level, because of the node ordering.

## Syntax

No keyword. The behaviour is automatic for the default solver and for `-matrix_pardiso`, which falls back
to the iterative solver.

## Parameters

| Parameter | Meaning |
|---|---|
| None | No input record. |

## Example

```tochnog
(
One quad4 bar solved with the default iterative solver.
)
echo -no
number_of_space_dimensions 2
materi_velocity
materi_stress
materi_strain_elasti
end_initia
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
post_point 0 0.5 0.5
check_combination -no
end_data
```

The bar runs with the default iterative solver and without a dense matrix allocation.

## Notes

The iterative solve multiplies with an assembled sparse (CSR) operator, see
[solver_bicg_csr_operator](solver_bicg_csr_operator.md). A failed factorization or convergence test of the
iterative solver is retried with SuperLU and then with the band LU, within a memory budget.

## Differences with the Professional version

- The GNU default solver is the iterative Bi-CG; the Professional default is a direct solver (PARDISO).
  Id: `SOLVER-DEFAULT`, see
  [DIVERGENCES-PROFESSIONAL.md](../DIVERGENCES-PROFESSIONAL.md).

## See also

[solver](solver.md), [solver_bicg_csr_operator](solver_bicg_csr_operator.md),
[matrix_pardiso](matrix_pardiso.md), [solver_matrix_symmetric](solver_matrix_symmetric.md)
