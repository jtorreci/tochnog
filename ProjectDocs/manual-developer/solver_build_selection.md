# solver_build_selection — developer

GNU build feature (2026-12-08): `TN_SOLVERS` selects the optional linear
solvers compiled into the binary; `scripts/build_variants.sh` builds the
minimal and the full binary.

## Where

- `scripts/build_safe.sh`, block "Linear solvers compiled in": parses
  `TN_SOLVERS` (`auto` | `minimal` | comma list of `superlu`,
  `suitesparse`, `amgcl`, `mkl_pardiso`; unknown names stop the build),
  `solver_wanted` / `solver_missing`, and sets per solver the compile
  flags and the link archives (`SUPERLU_INC` / `SUPERLU_A`, `SS_INC` /
  `SS_A`, `AMGCL_INC`, `MKL_INC` / `MKL_LIB`). On the C++ main line,
  `COMPILER_FLAGS` and `makefile` (`ALL_INCLUDE`) also pass
  `-I<repo>/third_party/superlu` for the vendored SuperLU headers (which
  remained in the repository root on the frozen `c-line`, tag
  `c-freeze-2026-12-22`). `TN_SOLVERS_BUILT` is printed after detection and in
  the summary.
- SuperLU off: `-DSUPERLU_USE=0`. `tnsuplu.h` defines `SUPERLU_USE 1`
  only when the build gives none. `so_suplu.c` is empty without SuperLU
  (the whole file sits inside the `SUPERLU_USE || ...` condition; its
  callers `so.cc solve_superlu_retry` and `so_linear.cc SuperLuSolver`
  are under the same condition).
- `so.cc solve()`: the not-compiled errors of `-matrix_superlu`,
  `-matrix_cholmod` / `-matrix_umfpack` and `-matrix_amgcl` name `TN_SOLVERS`
  and `build/tochnog-full`.
- `scripts/build_variants.sh [minimal|full ...]` (and `make minimal` / `make full`
  in `makefile`): `TN_SOLVERS=minimal TN_BIN=tochnog-minimal`
  and `TN_SOLVERS=auto TN_BIN=tochnog-full`, each a clean build with its
  unit tests and suite (`TN_SKIP_SUITE=1` skips the suite), then `rm -f ./*.o`
  (objects of different variants must never be mixed: the enum / define
  corruption of incremental builds).
- `suitesparse`: `scripts/build_suitesparse.sh` builds static SuiteSparse
  7.14.1 (`CHOLMOD`, `UMFPACK`, `AMD`, `CAMD`, `COLAMD`, `CCOLAMD`,
  `SuiteSparse_config`) without root into
  `external-downloads/suitesparse-7.14.1` (`-DTN_SUITESPARSE`); see
  `matrix_cholmod_umfpack`.
- `amgcl`: `scripts/fetch_amgcl.sh` fetches header-only AMGCL 1.5.1 (pinned
  sha256) into `external-downloads/amgcl-1.5.1` (`-DTN_AMGCL -isystem`); see
  `matrix_amgcl`.
- `mkl_pardiso` (never in `auto`): `-DTN_MKL_PARDISO
  -DTN_MKL_LIB_DIR='"<repo>/external-downloads/mkl-2026.2.2/lib"'`
  (the single quotes keep the C string through the make recipe shell) and
  `-ldl`. `so_linear.cc MklPardisoSolver` (row lists, CRS, zero-based)
  dlopens `libmkl_rt.so.3` with `RTLD_LOCAL`. The binary does not link
  MKL, so the MKL BLAS / LAPACK never interpose on the reference or
  OpenBLAS ones that the other solvers use. It sets the LP64 interface and
  the sequential threading layer, then runs `pardisoinit` with mtype 11
  (real unsymmetric) and `iparm[34] = 1`. Each call does phase 13, then
  phase -1. Fallback to the Bi-CG on any error, or when `iparm[13] > 0`
  (perturbed pivots: singular to working precision, the `-matrix_umfpack`
  rule); sticky `solve_mkl_pardiso_failed`. `so.cc`: `-matrix_pardiso`
  takes the MKL route when `linear_mkl_pardiso_available()`, otherwise the
  SuperLU route as before.
- `scripts/fetch_mkl.sh`: the PyPI wheel `mkl` 2026.2.2 (pinned sha256),
  16 runtime libraries and `LICENSE.txt` copied to
  `external-downloads/mkl-2026.2.2`.
- `scripts/fetch_openblas.sh`: Debian `libopenblas0-pthread`
  0.3.29+ds-3 (pinned sha256) extracted into
  `external-downloads/openblas-runtime` (real copies: no symlinks on the
  NAS); used at run time without rebuilding via
  `LD_LIBRARY_PATH=external-downloads/openblas-runtime:external-downloads/numlib-runtime`.

## Suite (build_safe.sh)

- `check_skip` / `N_CHECK_SKIP`: checks that need a solver left out are
  reported as SKIP, not OK, and counted in the summary.
- Without SuperLU: `superlu_solve1` checks the not-compiled error (rc != 0);
  `tslv_override` (run list) counts as OK on the not-compiled error and
  its check is skipped; `pardiso_superlu1` / `pardiso_bicg_fallback1`
  skipped; the `print_gid` option tests (`gid_opt_done`) are skipped when
  the Bi-CG breaks down on their singular meshes (the full binary solves
  them through the SuperLU retry).
- Without SuiteSparse: the four CHOLMOD / UMFPACK checks skipped.
- Without AMGCL: `matrix_amgcl1 / matrix_amgcl_unsymmetric1 /
  dynamic_disp_primary_amgcl1` skipped.

## Fixes found by the corpus A/B (2026-12-08)

- `so.cc disp_primary_gate`: the displacement-primary dynamics
  (`materi_dynamic < 1`) also runs with the assembled backends; see
  `dynamic_displacement_primary`. Before, every assembled solver missed
  the Professional target of `dynamic1` (0.0937873 vs 0.095889).
- `so.cc solve()` Cuthill-McKee ordering of the assembled solvers: it read
  `NODE_NODE` with `GET`, and the node of a single-node element
  (`-spring1`) has no record, so `spring1_projection1` stopped with
  "Error detected for data item : node_node". It now uses `GET_IF_EXISTS`
  with `nnod = 0`, as `solve_band_retry` does. Test
  `spring1_assembled_solver1`.
- Not a defect: `contact_both_targets_threads1` and
  `materi_plasti_maximum_iterations_default1` miss their targets with
  every assembled solver. Those targets pin a GNU Bi-CG run of a
  round-off-sensitive model (contact; plastic points that do not
  converge), not a Professional value.

## Hardcoded parameters

| name | value | meaning |
|---|---|---|
| `TN_SOLVERS` default | `auto` | `build/tochnog` (development) keeps every installed solver |
| `TN_SOLVERS_KNOWN` | `superlu suitesparse amgcl mkl_pardiso` | accepted names |
| `mkl_pardiso` | never in `auto` | proprietary (Intel Simplified Software License): only on explicit request |
| MKL PARDISO | mtype 11, phase 13, `iparm[34]` 1, sequential, LP64 | `so_linear.cc` |
| OpenBLAS | 0.3.29+ds-3, sha256 e3541ee2... | `scripts/fetch_openblas.sh` |

## External libraries

OpenBLAS (BSD-3-Clause), optional at run time. AMGCL (MIT). Intel oneMKL (proprietary ISSL, private builds only). SuperLU (BSD),
SuiteSparse (LGPL / GPL / BSD), see `matrix_cholmod_umfpack`.

## PETSc (not built, B8)

`tnpetsc.h` keeps `PETSC_USE 0`; `so_petsc.c` is entirely inside `#if
PETSC_USE` and `TN_SOLVERS` has no PETSc option. A `-matrix_iterative_petsc`
input stops with `Error: set PETSC_USE to 1 in tnpetsc.h`. Owner decision
2026-12-11: not built (the Professional 02-08-2026 has no PETSc; enabling
it needs MPI + PETSc and switches SuperLU off in `so.cc`). The legacy path
stays as it is; DIVERGENCES SOLVER-PETSC (class C).

## Pending

- MKL PARDISO: analysis reuse across steps (phase 22/33 with the kept
  handle), threads.
- A CMake build with `find_package` detection (owner: later).
- The `tochnog` target in `makefile` does not parse `TN_SOLVERS` directly:
  `scripts/build_safe.sh` (and the `make minimal` / `make full` phony targets
  via `scripts/build_variants.sh`) is the build entry point.
