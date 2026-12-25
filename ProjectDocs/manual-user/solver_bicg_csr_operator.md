# solver_bicg_csr_operator

The assembled sparse matrix with which the default iterative solver multiplies.

**Status:** complete

## Description

The default iterative solver (`-matrix_iterative_bicg`, and the iterative fallback of a failed direct or
multigrid solve) multiplies the system matrix by a vector on every iteration. Since the assembled operator,
`solve_iterative_bicg()` in `so_bicg.cc` assembles the element matrices once per solve into one compressed
sparse row matrix (`bicg_csr_build()`) and runs every product of that solve on it (`bicg_csr_sys()` and
`bicg_csr_rows()`). The matrix is released when the solve ends (`bicg_csr_free()`).

The rows and columns of the matrix are the free equations of the solve. A row of a node holds the free
equations of every node that shares an element with it; the columns of a row are sorted, and the values are
the element entries summed in element order. The nodal diagonal `node_lhside` is kept apart and added to the
product. The products are the same sums as those of the element-by-element product in another order: the
results agree up to round-off, and the number of iterations is unchanged.

The program falls back to the element-by-element product, and prints it as such with `print_solver -yes`,
when the tie elimination of a multi-point constraint is active (a small tied system), when the environment
variable `TN_BICG_EBE` is set, when the model has no element or no node, or when an assembled entry is not
found in the pattern. The fallback gives the same result.

There is nothing to set for the operator: it is automatic.

## Syntax

No record selects the operator. Two records change what the solver prints and how the rows are split:

```
print_solver -yes
options_processors <n>
```

`options_processors` is an integer record without index (`options_processors <n>`, alias `processors`, also
from the environment variable `TOCHNOG_OPTIONS_PROCESSORS`); see [processors](processors.md) and
[processors_maximum](processors_maximum.md). The environment variable `TN_BICG_EBE` switches the operator off
for a diagnostic run.

## Parameters

| Parameter | Meaning |
|---|---|
| `print_solver` | Switch. `-yes` prints the operator line of every iterative solve and the iterations with their errors; `-no` (default) prints nothing. |
| `options_processors` | Number of row blocks of the products. Each block runs on one thread of the pool. Default: every CPU available to the process, when `processors_maximum` is `-yes` (its default); otherwise 1. |

## Example

```tochnog
(
One quad4 bar under a moving top edge, one time step, with the
default iterative solver and the solver printout.
)
echo -no
number_of_space_dimensions 2
materi_velocity
materi_displacement
materi_stress
materi_strain_elasti
end_initia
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
bounda_time 2 0 0 1 0.02
control_timestep 0 1 1
post_point 0 0.5 0.5
check_combination -no
end_data
```

After the introductory message, the output prints `iterative solver: assembled CSR operator, rows 2 nonzeros 4`:
the matrix of this solve has two equations and four entries. The run exits with code 0.

## Notes

`print_solver -yes` prints one operator line per iterative solve:

```
iterative solver: assembled CSR operator, rows <n> nonzeros <nnz>
iterative solver: element-by-element operator, rows <n>
```

The second line appears when the element-by-element product is used (a tied system, or `TN_BICG_EBE` set).
After the operator line the printout lists the iteration number and the squared scaled residual of every
iteration, then the initial error, the check error, the final error and the true relative residual
`|b - A x| / |b|`; see [solver](solver.md) for the stop rules.

Threads. `options_processors <n>` splits the rows of the products into `n` blocks and runs the blocks on the
thread pool. Below 200000 nonzeros in the matrix the blocks run one after another on the calling thread,
because the wake-up of the pool costs more than the product of a small matrix; the result is the same. The
operator belongs to one solve and is built again by the next solve.

## Differences with the Professional version

- The default solver of the Professional is the direct PARDISO solver, which has no iterative operator. The
  assembled operator is an internal speed-up of the GNU iterative solver; the results of the GNU are the same
  as those of the element-by-element product. Id: `SOLVER-DEFAULT`, see
  [DIVERGENCES-PROFESSIONAL.md](../DIVERGENCES-PROFESSIONAL.md).

## See also

- [solver](solver.md)
- [solver_bicg_band_width](solver_bicg_band_width.md)
- [linear_solver_interface](linear_solver_interface.md)
- [processors](processors.md)

## History

- Since 2026-10-10 (F4 T9) the iterative solver assembles the element matrices once per solve into a
  compressed sparse row matrix instead of walking every element matrix on every iteration.
- The tie elimination of a multi-point constraint keeps the element-by-element product (2026-09-07).
- Since 2026-12-07 the products of a small matrix run on the calling thread; the row blocks run on the
  thread pool only above 200000 nonzeros.
