# solver_build_selection — developer

GNU build feature (2026-12-08): `TN_SOLVERS` selects the optional linear
solvers compiled into the binary; `scripts/build_variants.sh` builds the
minimal and the full binary.

## Where

- `scripts/build_safe.sh`, block "Linear solvers compiled in": parses
  `TN_SOLVERS` (`auto` | `minimal` | comma list of `superlu`,
  `suitesparse`, `mkl_pardiso`; unknown names stop the build),
  `solver_wanted` / `solver_missing`, and sets per solver the compile
  flags and the link archives (`SUPERLU_INC` / `SUPERLU_A`, `SS_INC` /
  `SS_A`). `TN_SOLVERS_BUILT` is printed after detection and in the
  summary.
- SuperLU off: `-DSUPERLU_USE=0`. `tnsuplu.h` defines `SUPERLU_USE 1`
  only when the build gives none. `so_suplu.c` is empty without SuperLU
  (the whole file sits inside the `SUPERLU_USE || ...` condition; its
  callers `so.cc solve_superlu_retry` and `so_linear.cc SuperLuSolver`
  are under the same condition).
- `so.cc solve()`: the not-compiled errors of `-matrix_superlu` and
  `-matrix_cholmod` / `-matrix_umfpack` name `TN_SOLVERS` and
  `build/tochnog-full`.
- `scripts/build_variants.sh`: `TN_SOLVERS=minimal TN_BIN=tochnog-minimal`
  and `TN_SOLVERS=auto TN_BIN=tochnog-full`, each a clean build with its
  suite, then `rm -f ./*.o` (objects of different variants must never be
  mixed: the enum / define corruption of incremental builds).
- `amgcl`: see `matrix_amgcl`.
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
  NAS).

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

## Pending

- MKL PARDISO: analysis reuse across steps (phase 22/33 with the kept
  handle), threads.
- A CMake build with `find_package` detection (owner: later).
- The makefile itself has no `TN_SOLVERS`: `scripts/build_safe.sh` is the
  build entry point.
