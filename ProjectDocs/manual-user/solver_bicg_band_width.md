# solver_bicg_band_width

The band width of the direct band LU that retries a failed solve of the iterative solver.

**Status:** complete

## Description

When the default iterative solver fails on a system, either by a breakdown or because it did not converge
within its iteration limit, `solve()` in `so.cc` retries the same system with a direct solver. The first retry
is SuperLU (`solve_superlu_retry()`); when that fails too, the retry is the LAPACK band LU
(`solve_band_retry()` in `so.cc`). No record starts the retry and no record sizes its storage.

`solve_band_retry()` builds the band matrix only at that moment, from the element matrices of the current
solve, the diagonal `node_lhside` and the expansion of a multi-point constraint tie. The band storage of
LAPACK holds every entry at most `kl` rows below and `ku` columns above the diagonal; here `kl` and `ku` are
the same band. The band is not estimated from the element type. `solve_band_retry()` measures the exact
largest distance between two coupled free equations over all assembled entries twice: once in the numbering
of the iterative solver (`solve_global_local`, in node order) and once in a Cuthill-McKee ordering of the
active nodes. It keeps the smaller of the two and orders the equations by it. Every entry therefore lies
inside the band, and the band holds no more room than the two orderings need.

The right-hand side of the retry is the original one; the retry returns the solution of the same system. The
ordering of the iterative solver is not changed.

## Syntax

The band LU retry has no keyword. It runs automatically after a failed iterative solve:

```
solver -matrix_iterative_bicg
```

The solver type must be the iterative one; `solver_bicg_stop` must stay at its default `-yes`, because `-no`
keeps the iterate of a failed solve and does not retry (see [solver](solver.md)). The direct band LU is also
available as a solver type of its own:

```
solver -matrix_lapack
```

## Parameters

None.

## Example

```tochnog
(
One quad4 bar under a moving top edge, one time step, solved by the
LAPACK band LU.
)
echo -no
number_of_space_dimensions 2
materi_velocity
materi_displacement
materi_stress
materi_strain_elasti
end_initia
solver -matrix_lapack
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

The output shows `Solving using Lapack Band Solver ...` and the number of equations; the run exits with code
0. The input runs the band factorization directly, through `BandLuSolver` in `so_linear.cc`; the retry of a
failed iterative solve builds the same factorization, with its own band width.

## Notes

Messages and limits of the retry (`solve_band_retry()` in `so.cc`).

- A breakdown rescued by the band LU prints one line per solve: `Warning: iterative solver breakdown, system
  solved with the direct band LU`. A rescue by the first retry prints `... with the direct SuperLU`.
- The band matrix needs `8 * ldmat * n + 24 * n` bytes, with `ldmat = 2 * kl + ku + 1` and `n` the number of
  free equations. When that exceeds 70 % of the room left in the process (the smaller of the headroom of the
  address-space limit and the available memory of the machine), the retry does not allocate it: the program
  prints `Error: the direct band LU retry does not fit in memory.` with the number of equations, the band
  width and the memory needed and available, followed by `The iterative solver failed and no direct solver
  fits in memory.`, and the run stops.
- A diagonal term below `EPS_MAT` (1e-8) is replaced by a positive replacement value before the factorization:
  the size of the time step when that is larger than `EPS_MAT`, else `EPS_MAT`.
- When LAPACK reports a singular band matrix, the run stops with `Error with Lapack direct solver.`

The direct band LU of `-matrix_lapack` (`BandLuSolver` in `so_linear.cc`) orders the nodes with a
Cuthill-McKee front and sizes its band from the node neighbours: `(1 + |i - j|) * nprinc` for two coupled
nodes at order positions `i` and `j`, at most the number of free equations, with `nprinc` the number of
principal unknowns per node. The retry measures the exact band instead.

## Differences with the Professional version

- The Professional default solver is the direct PARDISO solver and has no retry of an iterative solve. The
  GNU keeps the iterative default, and a failed iterative solve is retried with SuperLU and then with the
  band LU within a memory budget. Ids: `SOLVER-DEFAULT` and `C77`, see
  [DIVERGENCES-PROFESSIONAL.md](../DIVERGENCES-PROFESSIONAL.md).

## See also

- [solver](solver.md)
- [solver_bicg_csr_operator](solver_bicg_csr_operator.md)
- [linear_solver_interface](linear_solver_interface.md)

## History

- The band width of the retry was short by up to `nprinc - 1` equations per coupled node pair, because it
  was taken as `diff * nprinc` for two nodes `diff` node numbers apart. The fill wrote outside the band
  matrix and corrupted the retry; a coupled consolidation model returned a wrong pore pressure. Fixed on
  2026-09-14 with the bound `(1 + diff) * nprinc`.
- Since 2026-10-09 (F4 T7) the retry builds its band matrix only after a failure and measures the exact band
  of the two orderings.
- Since 2026-10-15 (C77) the retry refuses a band matrix above its memory budget instead of failing on the
  allocation.
