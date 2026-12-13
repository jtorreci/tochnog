# solver_build_selection

## Description

GNU build feature (2026-12-08): choose at build time which linear solvers
go into the Tochnog binary. Two binaries are ready to build:

| binary | solvers | needs at build time |
|---|---|---|
| `build/tochnog-minimal` | iterative Bi-CG (default) + LAPACK band LU (`-matrix_lapack`) | LAPACK / BLAS only |
| `build/tochnog-full` | the above + every optional solver installed (SuperLU, SuiteSparse CHOLMOD / UMFPACK, AMGCL) | the optional libraries |

The Bi-CG and the band LU are always compiled: the Bi-CG is the default
solver (as in the Professional) and the fallback of the direct solvers.

Why: the optional solvers are third-party libraries. A user who only
needs the default solver builds a binary with no extra dependency; a user
who wants the direct solvers builds them in.

## Usage

```
scripts/build_variants.sh                 # build/tochnog-minimal + build/tochnog-full
make minimal                              # same as scripts/build_variants.sh minimal
make full                                 # same as scripts/build_variants.sh full
scripts/build_variants.sh minimal         # only one of them
TN_SOLVERS=superlu,suitesparse TN_BIN=tochnog-mine scripts/build_safe.sh --clean
```

`TN_SOLVERS` (environment variable of `scripts/build_safe.sh`):

| value | meaning |
|---|---|
| `auto` (default) | every optional solver found installed; missing ones are left out with a message |
| `minimal` | no optional solver |
| `superlu,suitesparse,amgcl,...` | exactly these; the build stops when one is not installed |

Optional solvers and how to install them (no root needed):

| name | solver types | install |
|---|---|---|
| `superlu` | `-matrix_superlu`, `-matrix_pardiso` (solved by SuperLU) | `libsuperlu-dev`, or a local build in `external-downloads/superlu-6.0.1` |
| `suitesparse` | `-matrix_cholmod`, `-matrix_umfpack` | `scripts/build_suitesparse.sh` |
| `amgcl` | `-matrix_amgcl` (see `matrix_amgcl`) | `scripts/fetch_amgcl.sh` |
| `mkl_pardiso` | `-matrix_pardiso` solved by Intel oneMKL PARDISO; only when listed explicitly (see below) | `scripts/fetch_mkl.sh` |

The build prints `Linear solvers compiled in: ...`.

An input that asks for a solver that is not compiled in stops with an
error that names the build to use, for example:

```
Error: -matrix_superlu is not compiled in this binary: build with TN_SOLVERS=auto or a list with superlu (scripts/build_safe.sh), or use build/tochnog-full.
```

`-matrix_pardiso` without SuperLU warns once and solves with the Bi-CG
(as before).

## Differences between the two binaries

- Same results with the default solver on regular models (the Bi-CG code
  is the same).
- Singular systems (e.g. a mesh with an unsupported rigid body mode):
  when the Bi-CG breaks down, the full binary retries with SuperLU and
  then the band LU; the minimal binary only has the band LU, which stops
  with "Error with Lapack direct solver". Use the full binary for such
  models, or support the rigid body mode.

## Optimized BLAS (OpenBLAS)

`scripts/fetch_openblas.sh` puts OpenBLAS (BSD) in
`external-downloads/openblas-runtime`. Its `libblas.so.3` /
`liblapack.so.3` replace the reference ones at run time, no rebuild:

```
LD_LIBRARY_PATH=external-downloads/openblas-runtime:external-downloads/numlib-runtime build/tochnog-full model.dat
```

## Intel oneMKL PARDISO (private builds only)

The Professional solves `-matrix_pardiso` with PARDISO. Intel oneMKL
PARDISO is free of charge but proprietary (Intel Simplified Software
License), so it is never part of the GNU binaries: `auto` and
`build/tochnog-full` leave it out. To try it on your own machine:

```
scripts/fetch_mkl.sh          # oneMKL runtime from PyPI into external-downloads/mkl-2026.2.2 (~530 MB)
TN_SOLVERS=superlu,suitesparse,amgcl,mkl_pardiso TN_BIN=tochnog-mkl scripts/build_safe.sh --clean
```

In that build, `-matrix_pardiso` prints `Solving with Intel oneMKL
PARDISO (proprietary, private build)`. Tochnog opens the MKL library when
it runs (it is not linked in), with one thread, from the directory of
`scripts/fetch_mkl.sh`; the environment variable `TN_MKL_LIB_DIR` points
to another directory holding `libmkl_rt.so.3` (a binary moved to another
machine).

The MKL license does not let you redistribute such a binary under the GPL.
Keep it for private use. When PARDISO fails, or the matrix is singular to
working precision (perturbed pivots), the run warns once and continues
with the Bi-CG.

## Differences with the Professional version

The Professional ships one binary with its solvers built in (PARDISO
among them). The GNU makes the optional solvers a build choice. Intel MKL
PARDISO is not part of the GNU binaries (proprietary license); a private
build can include it (see above).

## Example

```
TN_SOLVERS=minimal TN_BIN=tochnog-minimal scripts/build_safe.sh --clean
build/tochnog-minimal model.dat
```
