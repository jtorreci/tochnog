# check_solver

Warns about small diagonal terms of the system matrix in the band LAPACK solver.

**Status:** complete

## Description

`check_solver <eps>` makes the band LU solver inspect the diagonal of the
assembled matrix before it calls LAPACK. For every equation whose diagonal term
has an absolute value below `eps`, the program prints a warning with the
equation number, the diagonal value and `eps`, and then continues the solve. A
small diagonal term often points to an input problem, such as a missing
stiffness or a wrong boundary condition; such a matrix can be singular or nearly
singular.

The check is part of `BandLuSolver::solve()` in `so_linear.cc`. That solver is
selected by `options_solver -matrix_lapack`, by `solver -matrix_lapack`, by
`control_solver <index> -matrix_lapack` (accepted spelling of
`control_options_solver`), and by the eigen route (`control_eigen`), which uses
the band solver for its matrix solves. The default Bi-CG solver and the other
direct solvers do not run the check, and neither does the band retry after an
iterative solver failure (`solve_band_retry()` in `so.cc`, which calls LAPACK
directly).

## Syntax

```
check_solver <eps>
```

`check_solver` is a `DOUBLE_PRECISION` record of length 1 without an index
(`db_records.cc`). `top.cc` reads it into `check_solver_eps` with the default 0
(`init_state.h`).

## Parameters

| Parameter | Meaning |
|---|---|
| `eps` | Threshold for the absolute value of a diagonal term. A value greater than 0 enables the check; 0 (the default) and negative values disable it. |

## Example

A complete elastic model solved with the band LAPACK solver. The diagonals of
this model are 0.5, so the deliberately large tolerance 1e9 triggers the warning
for all four equations:

```tochnog
echo -no
number_of_space_dimensions 2
materi_velocity
materi_displacement
materi_stress
end_initia
node 1 0 0
node 2 1 0
node 3 0 1
node 4 1 1
element 1 -quad4 1 2 3 4
group_type 0 -materi
group_materi_elasti_young 0 1
group_materi_elasti_poisson 0 0
group_materi_memory 0 -total_linear
bounda_dof 0 1 -velx
bounda_dof 1 3 -velx
bounda_dof 2 1 -vely
bounda_dof 3 2 -vely
bounda_time 0 0 0 1 0
bounda_time 1 0 0 1 0
bounda_time 2 0 0 1 0
bounda_time 3 0 0 1 0
control_timestep 0 1 1
options_solver -matrix_lapack
check_solver 1.e9
end_data
```

The run prints `Solving using Lapack Band Solver ...` and, for each of the four
equations, `Warning: small diagonal term in equation <n> (0.5 < eps=1e+09).`,
and completes with exit status 0.

## Output

For every equation whose diagonal term is smaller than `eps`:

```
Warning: small diagonal term in equation <n> (<value> < eps=<eps>).
This normally indicates a problem in the input file.
```

`<n>` is the 0-based row position plus one.

## Notes

- Implementation: `BandLuSolver::solve()` in `so_linear.cc`. The warning is
  written with `tn::out()`, not through `pri()`, so `check_warning -no` does not
  hide it.
- The check does not stop the run. A singular matrix is reported by LAPACK
  instead: `dgbsv` returns a non-zero `info` and the run stops with
  `Error with Lapack band solver.`
- The band retry `solve_band_retry()` in `so.cc` builds its own matrix and
  calls LAPACK without this check.

## Differences with the Professional version

None known.

## See also

- [solver](solver.md)
- [linear_solver_interface](linear_solver_interface.md)
- [check_warning](check_warning.md)
