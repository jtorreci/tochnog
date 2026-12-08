# matrix_cholmod_umfpack — developer

GNU extension (2026-12-07): the SuiteSparse direct solvers CHOLMOD
(sparse Cholesky) and UMFPACK (sparse LU) as `LinearSolver` backends
(see `linear_solver_interface`), selected with the solver types
`-matrix_cholmod` / `-matrix_umfpack`.

## Where

- `scripts/build_suitesparse.sh`: downloads SuiteSparse 7.14.1 (pinned
  sha256), builds the static libraries of SuiteSparse_config, AMD, CAMD,
  COLAMD, CCOLAMD, CHOLMOD and UMFPACK without root (cmake from a Python
  venv when there is none; BLAS / LAPACK from
  `external-downloads/numlib-runtime`, reference, 32-bit integers; no
  OpenMP, CUDA or Fortran) and installs them with their headers into
  `external-downloads/suitesparse-7.14.1/{lib,include/suitesparse}`.
- `scripts/build_safe.sh`: when `libcholmod.a` and `libumfpack.a` exist
  there, compiles with `-DTN_SUITESPARSE -I.../include/suitesparse` and
  links the seven `.a` inside the `--start-group`; otherwise the build is
  the previous one. The suite checks run only with SuiteSparse.
- `tochnog.h` / `tochnog-mod.h`: `MATRIX_CHOLMOD`, `MATRIX_UMFPACK`,
  appended before `LAST_DUMMY` (the `.dbs` stores record enum values, e.g.
  `force_element_edge_water ... -1472`: an insertion in the middle of the
  enum changes the output of unrelated models). `database.cc`: names.
- `so_linear.h`: `LINEAR_SOLVER_CHOLMOD`, `LINEAR_SOLVER_UMFPACK`,
  `linear_suitesparse_available()`.
- `so_linear.cc` (`#ifdef TN_SUITESPARSE`): `SuiteSparseState ss_state`
  (anonymous namespace) and `class SuiteSparseSolver : SparseListSolver`
  (`solve`, `pack`, `symmetric`, `reject_cholmod`, `singular`,
  `solve_cholmod`, `solve_umfpack`); `linear_solver_create()`. Without
  `TN_SUITESPARSE` only `linear_suitesparse_available()` returning 0.
- `so.cc` `solve()`: `task==-MATRIX_CHOLMOD / -MATRIX_UMFPACK` sets
  `suitesparse_kind` (stops with an error when SuiteSparse is not linked;
  the Bi-CG once `solve_suitesparse_failed`); a failed `solve()` creates
  the Bi-CG `linear_fallback` as the `-matrix_pardiso` route does.

## Design

- Storage: the column lists of `SparseListSolver(1)` (insertion order,
  zero entries skipped, diagonal slot from `add_node_diagonal`), packed
  into compressed columns with the rows sorted (`std::sort` per column),
  64-bit indices (`cholmod_l_*`, `umfpack_dl_*`).
- Symbolic analysis reuse: the pattern `(n, Ap, Ai)` of the last analysis
  is kept in `ss_state`; while it is unchanged only the numerical
  factorization runs (CHOLMOD `cholmod_l_factorize` on the kept `L`,
  UMFPACK `umfpack_dl_numeric` on the kept `Symbolic`). A new pattern
  frees both (`forget_analysis`).
- CHOLMOD: `stype = -1` (lower triangle; the upper one is ignored), so
  symmetry is tested first on the assembled matrix with the test of the
  Bi-CG (`|a_ij - a_ji| / max(|a_ij|, |a_ji|) > SS_EPS_SYMMETRY` for
  entries above `SS_EPS_SCALE`). Not symmetric, or `CHOLMOD_NOT_POSDEF` /
  `L->minor < n`: `reject_cholmod` (one warning, sticky
  `cholmod_rejected`) and UMFPACK for the rest of the run.
- Singular to working precision: `cholmod_l_rcond` (squared ratio of the
  extreme diagonal entries of L) or `Info[UMFPACK_RCOND]` (ratio of the
  extreme diagonal entries of U) below `SS_RCOND_MIN`, or the UMFPACK
  status `UMFPACK_WARNING_singular_matrix`: one warning, `solve()`
  returns 0, so.cc solves with the Bi-CG for the rest of the run. Found on
  `test-2014/iface_expansion` (vely free everywhere: rigid body mode in
  y, rcond 1.58e-32): the UMFPACK solution carried a shear stress of -44
  where the Bi-CG and SuperLU give 0; the Bi-CG solves the consistent
  singular system. Regular models have rcond 0.1 - 0.4 (the analytic
  tests).
- Messages: banner once per kind; warnings start with
  `Warning: -matrix_cholmod` / `Warning: -matrix_umfpack`.

## Hardcoded parameters

| name | value | meaning |
|---|---|---|
| `SS_EPS_SCALE` | 1e-10 | entries below it skip the symmetry test (as the Bi-CG) |
| `SS_EPS_SYMMETRY` | 1e-8 | relative asymmetry that rejects CHOLMOD (as the Bi-CG) |
| `SS_RCOND_MIN` | `DBL_EPSILON` | reciprocal condition below which the factorization is singular to working precision |
| `SS_VERSION` / `SS_SHA256` | 7.14.1 / 81e560e1... | `scripts/build_suitesparse.sh` |
| UMFPACK `PRL` | 0 | no UMFPACK printing; other controls at their defaults (iterative refinement 2 steps) |
| CHOLMOD `print` | 0 | no CHOLMOD printing; supernodal / AMD defaults |

## External libraries

SuiteSparse 7.14.1 (Tim Davis): CHOLMOD Core LGPL-2.1+, CHOLMOD
Supernodal and UMFPACK GPL-2.0+, AMD / CAMD / COLAMD / CCOLAMD and
SuiteSparse_config BSD-3; all compatible with the GPL-2.0+ of Tochnog.
Reference BLAS / LAPACK of numlib-runtime (no optimized BLAS: the
supernodal kernels are not as fast as they can be).

## Verification

- Tests (test-2026, checks in `build_safe.sh`): `matrix_cholmod1`
  (analytic bar, banner, no fallback), `matrix_umfpack1`,
  `matrix_cholmod_unsymmetric1` (exactly one not-symmetric warning),
  `matrix_umfpack_singular1` (one singular warning, Bi-CG, default
  stresses). Suite 1730 OK / 0 FALLO.
- Corpus on omen (2081 inputs: Pro test/other, sfnet, test-2014,
  test-2026; 1 thread, 300 s per run), final binary:
  - default solver: every `.dbs` strictly identical to the binary before
    this feature (03b5969; 1869 inputs with a `.dbs`), every exit code
    equal. Before the enums moved to the end, excavate1 / force5 differed
    in a stored enum value (see Where).
  - maximum relative difference against the default Bi-CG per input
    (numeric tokens scaled by the largest value of the same record;
    timestamps, solver records and residuals excluded):

    | solver | <= 1e-9 | <= 1e-6 | <= 1e-3 | > 1e-3 | not comparable |
    |---|---|---|---|---|---|
    | CHOLMOD | 1787 | 43 | 7 | 29 | 3 |
    | UMFPACK | 1785 | 45 | 8 | 29 | 2 |
    | SuperLU | 1779 | 45 | 8 | 16 | 19 |

    The > 1e-3 inputs are the SuperLU ones plus 13 that SuperLU does not
    solve: the singular `print_gid` meshes (after the fallback the Bi-CG
    starts on the Cuthill-McKee numbering: the null-space part of the
    solution differs, 6e-3 on `element_dof`, same exit code) and
    post_element_force_2d_beam_inclined1 (5e-3).
  - exit codes of CHOLMOD / UMFPACK vs the default Bi-CG differ on 11
    inputs, the same ones as SuperLU (direct vs iterative: the DEV-B
    displacement-primary gate needs the Bi-CG: dynamic1/2/8,
    control_materi_dynamic_only1/half1; round-off of contact / Mohr-Coulomb
    targets: contact_both_targets_threads1,
    materi_plasti_maximum_iterations_default1; large1 timeout; ho_mech1/2
    timeout-bound; spring1_projection1 fails with any
    TOCHNOG_OPTIONS_SOLVER, pre-existing). The 15 `print_gid` tests and
    contac4 / iface_expansion, which SuperLU fails, pass.
  - the singular fallback fires on 30 inputs (UMFPACK), e.g. the
    `print_gid` meshes, contac4, iface_expansion, the 3D msf_errors /
    geometry_* tests.
  - models sensitive to the solver (dynamic6, examp16/17, taylor3,
    post_calcul_static_pressure1, qsri3d_beam, axisym5): CHOLMOD, UMFPACK
    and SuperLU differ from the Bi-CG (and from each other) by the same
    amount (2e-2 - 1 relative on some record): ill-conditioned or
    path-dependent models, not a CHOLMOD / UMFPACK defect.
- Timing on omen (1 thread, wall s / peak MB; `rej` = CHOLMOD ran
  UMFPACK):

  | model | Bi-CG | SuperLU | CHOLMOD | UMFPACK |
  |---|---|---|---|---|
  | steady (2D, F6) | 131 / 22 | 95 / 22 | 94 / 23 (rej) | 95 / 22 |
  | big (2D, F6) | 374 / 586 | 326 / 595 | **269** / 668 | 295 / 629 |
  | mact (2D, F6) | 166 / 36 | 153 / 39 | 152 / 36 | 154 / 37 |
  | force11 (3D) | > 3600 (F4 T9) | 107 / 299 | 107 / 300 | 108 / 299 |
  | large1 (3D) | **244** / 981 | > 1800 / 2978 | > 1800 / 3684 (rej) | > 1800 / 3685 |
  | large2 (3D) | 202 / 61 | 144 / 82 | 150 / 98 (rej) | 149 / 98 |
  | large3 (3D) | 400 / 69 | 399 / 68 | 400 / 68 | 402 / 68 |

  CHOLMOD pays off on symmetric systems (big: -28 % vs the Bi-CG, -18 %
  vs SuperLU, +15 % memory); on the mixed velocity-stress systems it
  runs UMFPACK, which is on par with SuperLU. Large 3D models (large1)
  exceed the 4 GB cap and 30 min with any direct solver and the
  reference BLAS: the Bi-CG stays the right default there.

## Pending

- Optimized BLAS (OpenBLAS) for the supernodal CHOLMOD and UMFPACK
  kernels; METIS ordering (not built).
- `-matrix_cholmod` runs UMFPACK on the mixed velocity-stress systems of
  the GNU (not symmetric); a symmetric displacement formulation would let
  CHOLMOD solve them.
- The `LinearSolver` interface has no separate analyze / factorize steps:
  the reuse state lives in `ss_state` (one solver matrix at a time).
