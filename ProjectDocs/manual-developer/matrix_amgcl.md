# matrix_amgcl — developer

GNU extension (2026-12-08): AMGCL as a `LinearSolver` backend
(`linear_solver_interface`), solver type `-matrix_amgcl`.

## Where

- `scripts/fetch_amgcl.sh`: AMGCL 1.5.1 GitHub tarball (pinned sha256),
  headers copied to `external-downloads/amgcl-1.5.1/amgcl`.
- `scripts/build_safe.sh`: `amgcl` in `TN_SOLVERS`. It compiles with
  `-DTN_AMGCL -isystem external-downloads/amgcl-1.5.1`; `-isystem`
  silences the warnings about the unused OpenMP pragmas.
- `tochnog.h`: `MATRIX_AMGCL`, appended before `LAST_DUMMY`.
  `database.cc` gives its name.
- `so_linear.h`: `LINEAR_SOLVER_AMGCL`, `linear_amgcl_available()`.
- `so_linear.cc`: `class AmgclSolver : SparseListSolver(0)` under
  `#ifdef TN_AMGCL`. It uses row lists, packed into CRS with the columns
  sorted. The solver type is
  `make_solver<amg<builtin<double>, smoothed_aggregation, spai0>, bicgstab>`,
  with `AMGCL_NO_BOOST` (parameters set in code, no property tree).
- `so.cc solve()`: `task==-MATRIX_AMGCL` sets `assembled_kind` (renamed
  from `suitesparse_kind`). A failed `solve()` takes the Bi-CG route of
  the SuiteSparse solvers and sets the sticky `solve_amgcl_failed`.

## Design

- The preconditioner is rebuilt for every solve. Reusing the hierarchy
  across steps (rebuild only the values) is pending.
- No block structure: the dofs of one node are not grouped. Block
  aggregation is pending.
- Serial: compiled without `-fopenmp`, so the OpenMP pragmas are ignored.

## Hardcoded parameters

| name | value | meaning |
|---|---|---|
| `AMGCL_TOL` | 1e-10 | relative residual of BiCGStab |
| `AMGCL_MAXITER` | 1000 | iteration limit; beyond it, the Bi-CG fallback |
| coarsening / smoother | smoothed aggregation / SPAI-0 | AMGCL defaults otherwise |

## External libraries

AMGCL 1.5.1 (Denis Demidov), MIT. It is header-only and used without
Boost.

## Verification

- Tests: `matrix_amgcl1` (analytic bar, banner, no fallback) and
  `matrix_amgcl_unsymmetric1` (velocity-stress system, Professional
  targets, converges without fallback). Suite: 1733 OK / 0 FALLO.

## Pending

- OpenMP build of AMGCL (thread sweep C159), hierarchy reuse, block
  aggregation for elasticity.
