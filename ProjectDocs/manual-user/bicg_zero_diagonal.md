# bicg_zero_diagonal

## What it does

With `solver -matrix_iterative_bicg`, a solver equation without stiffness
(a zero row, e.g. a node that only belongs to partially deleted elements
of `control_mesh_delete_geometry` with a delete factor between 0 and 1)
gets the same replacement diagonal as the direct solvers: the time
increment (C145). The preconditioner and the operator both use it, so the
iterative solve converges instead of breaking down (BACKLOG C130,
2026-12-09).

## Why it is useful

Before, such an equation kept a zero row while its right-hand side held
the frozen released load: the Bi-CG broke down in every iteration and the
solve was repeated with SuperLU ("Warning: iterative solver breakdown,
system solved with the direct SuperLU"). The results were right but
every iteration paid for two solves. The Professional example
`other/geometry_moving1` printed 2200 breakdowns; it now prints none.

## Input

No new record: it applies to every `-matrix_iterative_bicg` solve.

## Example

`validation-suite/test-2026/bicg_zero_diagonal_delete1.dat`: the
`delete_gravity_stiffless1` model with the Bi-CG solver; same targets
as the direct solve (node 7 vely -740, disy -184) and no breakdown.

## Differences with the Professional version

None known: the stiffless equation takes the time increment as diagonal
in both programs (C145); the Professional solves its `geometry_moving1`
example with the Bi-CG without fallback messages.
