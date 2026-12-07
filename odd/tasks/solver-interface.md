# solver-interface

Objective: put the linear solvers of `solve()` (so.cc) behind one `LinearSolver` interface, bit-identical to the current code, so new backends plug in and are selected by configuration.
Branch: dev/solver-interface (from cc517ec). Delivery: ask-on-risk, work-unit commits. Runner: `scripts/build_safe.sh --clean` (suite) + strict `.dbs` A/B against the cc517ec binary on omen (`scripts/remote_run.sh`).

## Specs

- S1. Owner (2026-12-07): "sí, arrancá con la interfaz bit-idéntica". Context (owner, same day): "la convergencia es en entrada y salida. El solver puede cambiar sin problema. [...] ¿podríamos tener el código de modo que fuera más o menos "agnóstico" ante el solver y que fuera configurable?"
- S2. Interface (assistant proposal accepted by S1): one assembled system, a `LinearSolver` with analyze / factorize / solve steps (for the current backends: allocate, add entries, solve in place), selected by the existing `solver` / `control_solver` records. First step: the three current backends (Bi-CG, SuperLU, band LU, plus the PETSc stub) and their fallbacks (Bi-CG -> SuperLU retry -> band LU retry; `-matrix_pardiso` SuperLU -> Bi-CG) behind the interface.
- S3. Bit-identical: the final `.dbs` of every corpus input equal (strict, timestamps excluded) to the cc517ec binary, at 1 and 4 threads; same messages in the log; same exit codes.
- S4. Assumption: eigen (`control_eigen`) keeps its band fill (matlin / matss) next to the band backend; the DEV-B displacement-primary second solve stays in `solve()`; no new backend in this feature.

## Tasks

| id | specs | route | status | evidence |
|---|---|---|---|---|
| T1 | S3 | inline | pending | coverage pin: `-matrix_lapack` test (analytic target), green on cc517ec |
| T2 | S2, S3 | inline | pending | so_linear.h interface; band, sparse-list (SuperLU / PETSc) and Bi-CG backends; fallback chain in one function |
| T3 | S3 | inline (omen runs) | pending | suite + strict corpus A/B 1 and 4 threads vs cc517ec |
| T4 | S1, S2 | inline | pending | user + developer manual (`linear_solver_interface`), SEGUIMIENTO, READMEs |

## Log

- L1 (2026-12-07) Owner: "sí, arrancá con la interfaz bit-idéntica"
- L2 (2026-12-07) Map (explorer): solve() so.cc:601-1752 phases a-r; every backend returns the solution in `solve_b` (in place); `solve_b_temp` 1-based rhs copy for the retries; Bi-CG uses the identity numbering, every other route the Cuthill-McKee front (so.cc:987-1036), and the pardiso -> Bi-CG fallback runs on the CM numbering; SuperLU main path columns in insertion order (`sparse_list_add`, zero values skipped), the SuperLU retry sorts and merges (different order: keep both as they are); no test for `-matrix_lapack`, eigen, or a successful Bi-CG retry in test-2026 (the corpus A/B covers them: test-2014 eigen inputs, breakdown cases).
