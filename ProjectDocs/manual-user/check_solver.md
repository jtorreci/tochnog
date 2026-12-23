# check_solver

Warns about small diagonal terms of the system matrix before the band LU solver solves it.

**Status:** complete

## Description

`check_solver <eps>` makes the direct band LU solver inspect the diagonal
terms of the matrix before solving. When the absolute value of a diagonal
term is smaller than `eps`, a warning is printed with the equation number and
the value. A small diagonal term usually indicates a problem in the input
file, such as an undefined stiffness or an incorrect boundary condition, and
would otherwise lead to a singular or nearly singular matrix.

The check is made by the direct band LU solver, which is used with
`options_solver -matrix_lapack` (or `control_solver <index> -matrix_lapack`)
and by the eigen route (`control_eigen`). The default iterative Bi-CG solver
and the other solvers do not run it. The check does not stop the run; it is
disabled by default.

## Syntax

```
check_solver <eps>
```

## Parameters

| Parameter | Meaning |
| --- | --- |
| `eps` | Tolerance for the diagonal terms. A diagonal term whose absolute value is smaller than `eps` triggers a warning with the equation number. A value larger than 0 enables the check; the default 0 disables it. |

## Example

A complete elastic model solved with the band LU solver and checked for small
diagonal terms:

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
check_solver 1.e-6
end_data
```

The output contains `Solving using Lapack Band Solver ...`; the diagonals of
this model are well above the tolerance, so no warning appears and the run
completes with `CPU time`.

## Output

For every equation whose diagonal term is smaller than `eps`:

```
Warning: small diagonal term in equation <n> (<value> < eps=<eps>).
This normally indicates a problem in the input file.
```

## Notes

- The check lives in the band LU backend (`BandLuSolver::solve()` in
  `so_linear.cc`). The direct band LU retry that the iterative solver performs
  after a failure calls LAPACK directly and does not run `check_solver`.
- The warning is written directly to the standard output, not through
  `pri()`; `check_warning -no` does not hide it.
- The solver continues after the warning; an actually singular matrix is
  reported by the solver itself.

## Differences with the Professional version

No known differences.

## See also

- [solver](solver.md)
- [linear_solver_interface](linear_solver_interface.md)
- [check_warning](check_warning.md)
