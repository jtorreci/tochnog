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
| T1 | S3 | inline | done (6b857f4) | coverage pin: `-matrix_lapack` test (analytic target), green on cc517ec |
| T2 | S2, S3 | inline | done (03b5969) | so_linear.h interface; band, sparse-list (SuperLU / PETSc) and Bi-CG backends; fallback chain in one function |
| T3 | S3 | inline (omen runs) | done | L3: suite + strict corpus A/B 1 and 4 threads vs cc517ec |
| T4 | S1, S2 | inline | done | user + developer manual (`linear_solver_interface`), SEGUIMIENTO, READMEs |

## Log

- L1 (2026-12-07) Owner: "sí, arrancá con la interfaz bit-idéntica"
- L2 (2026-12-07) Map (explorer): solve() so.cc:601-1752 phases a-r; every backend returns the solution in `solve_b` (in place); `solve_b_temp` 1-based rhs copy for the retries; Bi-CG uses the identity numbering, every other route the Cuthill-McKee front (so.cc:987-1036), and the pardiso -> Bi-CG fallback runs on the CM numbering; SuperLU main path columns in insertion order (`sparse_list_add`, zero values skipped), the SuperLU retry sorts and merges (different order: keep both as they are); no test for `-matrix_lapack`, eigen, or a successful Bi-CG retry in test-2026 (the corpus A/B covers them: test-2014 eigen inputs, breakdown cases).
- L3 (2026-12-07) T2/T3: so_linear.h/.cc (BandLuSolver, SparseListSolver -> SuperLuSolver / PetscSolver, BicgSolver), solve() assembles through add() / add_node_diagonal(), the pardiso Bi-CG fallback is a second backend (the SuperLU lists stay allocated as before: the retry memory budgets read VmSize). Suite 1722 OK, audit 0. Strict A/B on omen vs cc517ec (one.sh / all.sh in the scratch solvab dir; 2081 inputs x 1 and 4 threads): .dbs identical everywhere; rc equal except geometry_moving1 4 threads (base timeout 120 s; rerun 900 s: identical .dbs, same target miss -0.353965 vs -0.348913, pre-existing thread-count sensitivity -> BACKLOG C159). Log diffs: timeout-cut runs, peak-memory lines, binary name in an assert, and the error message printed from a worker on 4 threads (base vs base: 3 different logs in 3 runs, pre-existing race). Final binary byte-identical to the A/B binary.
