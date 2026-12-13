# bicg_zero_diagonal (developer)

BACKLOG C130, 2026-12-09.

## Where

- `so_bicg.cc` `bicg_zero_diagonal_row(i, Ad1, Ad2, p_tmp, residue)`:
  called from both operator paths, `bicg_csr_sys()` (assembled CSR) and
  `solve_iterative_bicg_sys()` (element by element), when the summed
  diagonal `p_tmp[i]` is below `EPS_P` (1e-10). It sets `p_tmp[i]` to the
  replacement diagonal zd (the Jacobi preconditioner then gives
  p_i = 1/sqrt(zd)), marks the equation (`solve_zero_diagonal_mark`, the
  C145 iteration rules of so.cc) and adds the diagonal action to row i:
  Ad1 += zd p_i^2 d1_i, Ad2 += zd p_i^2 d2_i (Bi-CG only),
  residue -= zd p_i^2 x_i.
- `so.cc` `solve_zero_diagonal_value()`: returns `solve_zero_diagonal`
  (the time increment, EPS_MAT without one), set at each `solve()` entry.

## Before

`p_tmp[i] = 1` with a zero operator row: the preconditioned system was
inconsistent when b_i != 0 (the frozen released load of slow deletion),
Bi-CG broke down and so.cc retried with SuperLU.

## Verification

`bicg_zero_diagonal_delete1` (pv_case: targets of
`delete_gravity_stiffless1`, no "breakdown" in the output; old binary 12
breakdowns). Professional `other/geometry_moving1`: 2200 breakdowns -> 0,
targets met, wall time 74 s -> 70 s (the fallback is no longer the
dominant cost; the 180 s per 200 steps of 2026-11-08 predates the CSR
operator and the F6 thread pool).
