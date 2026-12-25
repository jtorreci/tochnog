# solver_build_selection

Chooses at build time which linear solvers are compiled into the Tochnog binary.

**Status:** GNU extension

## Description

The iterative Bi-CG and the LAPACK band LU are compiled into every binary: the Bi-CG is the default solver
and the fallback of the direct solvers, and the band LU is the last retry of a failed iterative solve. The
other solvers are third-party libraries with their own licenses. A build decides which of them are linked:

- `build/tochnog-minimal` holds the Bi-CG and the band LU only. It needs BLAS and LAPACK and nothing else at
  build time or at run time.
- `build/tochnog-full` holds the two and every optional solver that is installed: SuperLU, SuiteSparse
  (CHOLMOD and UMFPACK) and AMGCL. Intel oneMKL PARDISO is never part of it.

`scripts/build_safe.sh` reads the environment variable `TN_SOLVERS`, links the optional solvers it asks for
and prints the line `==> Linear solvers compiled in: ...` with the list. `scripts/build_variants.sh` builds the
two binaries above through that script.

An input that asks for a solver type that is not compiled in stops with an error that names the build to use;
see Notes.

## Syntax

```
scripts/build_variants.sh                  # build/tochnog-minimal and build/tochnog-full
scripts/build_variants.sh minimal          # one of them: minimal or full
make minimal                               # same as scripts/build_variants.sh minimal
make full                                  # same as scripts/build_variants.sh full
TN_SOLVERS=superlu,suitesparse TN_BIN=tochnog-mine scripts/build_safe.sh --clean
```

`TN_SOLVERS` is an environment variable of `scripts/build_safe.sh`; `TN_BIN` names the binary it writes,
`build/<TN_BIN>` (default `tochnog`). The script accepts `--clean` to remove the object files and rebuild
everything, `TN_SKIP_UNIT=1` to skip the C++ unit tests after the build, `TN_SKIP_SUITE=1` to skip only its
internal test suite, and `TN_CHECK_ONLY=1` to run the suite on an existing `build/<TN_BIN>` without compiling.

## Parameters

| Parameter | Meaning |
|---|---|
| `TN_SOLVERS=auto` | Default. Every optional solver that is installed is linked, except `mkl_pardiso`. A missing one is left out with a message that names it. |
| `TN_SOLVERS=minimal` | No optional solver. |
| `TN_SOLVERS=<list>` | A comma-separated list of `superlu`, `suitesparse`, `amgcl`, `mkl_pardiso`. The build stops when one of them is not installed. |
| `TN_BIN=<name>` | Name of the binary under `build/`. Default `tochnog`. |
| `TN_SKIP_SUITE=1` | Skip only the internal test suite; the C++ unit tests still run unless `TN_SKIP_UNIT=1`. |
| `TN_SKIP_UNIT=1` | Skip the C++ unit tests (`tests/unit`, `scripts/unit_tests.sh`) after the build. |
| `TN_CHECK_ONLY=1` | Run the internal test suite on the existing `build/<TN_BIN>`; no build. |

| Name | Solver types | Where the build looks | How to install it |
|---|---|---|---|
| `superlu` | `-matrix_superlu`, and `-matrix_pardiso` | The system SuperLU (`/usr/lib/x86_64-linux-gnu/libsuperlu.so` or `.a`), then `external-downloads/superlu-6.0.1`, then `external-downloads/superlu-4.3` | The package `libsuperlu-dev`, or `scripts/install_superlu.sh` for a local 4.3 |
| `suitesparse` | `-matrix_cholmod`, `-matrix_umfpack` | `external-downloads/suitesparse-7.14.1` | `scripts/build_suitesparse.sh` (no root) |
| `amgcl` | `-matrix_amgcl` | `external-downloads/amgcl-1.5.1` | `scripts/fetch_amgcl.sh` (header only, no root) |
| `mkl_pardiso` | `-matrix_pardiso` solved by Intel oneMKL PARDISO | `external-downloads/mkl-2026.2.2` | `scripts/fetch_mkl.sh`; only when listed explicitly, never with `auto` or `full` |

## Example

```tochnog
(
One quad4 bar under a moving top edge, one time step, with the
optional SuperLU solver. It runs in a binary built with superlu.
)
echo -no
number_of_space_dimensions 2
materi_velocity
materi_displacement
materi_stress
materi_strain_elasti
end_initia
solver -matrix_superlu
node 1 0 0
node 2 1 0
node 3 0 1
node 4 1 1
element 1 -quad4 1 2 3 4
group_type 0 -materi
group_materi_memory 0 -total_linear
group_materi_elasti_young 0 1000.
group_materi_elasti_poisson 0 0.3
geometry_line 1 0 0 1 0 0.01
geometry_line 2 0 0 0 1 0.01
geometry_line 3 0 1 1 1 0.01
bounda_dof 0 -geometry_line 1 -vely
bounda_dof 1 -geometry_line 2 -velx
bounda_dof 2 -geometry_line 3 -vely
bounda_time 2 0 0 1 0.02
control_timestep 0 1 1
post_point 0 0.5 0.5
check_combination -no
end_data
```

The input solves with SuperLU (`Solution Found` in the output) and exits with code 0 in a binary built with
`TN_SOLVERS=auto`, `full` or a list that contains `superlu`. Look at the `Linear solvers compiled in:` line of
the build to see which optional solvers a binary has.

## Notes

An input that asks for a solver type that is not compiled in stops with one of these messages:

```
Error: -matrix_superlu is not compiled in this binary: build with TN_SOLVERS=auto or a list with superlu (scripts/build_safe.sh), or use build/tochnog-full.
Error: -matrix_cholmod and -matrix_umfpack are not compiled in this binary: run scripts/build_suitesparse.sh and build with TN_SOLVERS=auto or a list with suitesparse (scripts/build_safe.sh), or use build/tochnog-full.
Error: -matrix_amgcl is not compiled in this binary: run scripts/fetch_amgcl.sh and build with TN_SOLVERS=auto or a list with amgcl (scripts/build_safe.sh), or use build/tochnog-full.
```

`-matrix_pardiso` without SuperLU and without oneMKL PARDISO does not stop: it prints one warning and solves
with the iterative Bi-CG (see [matrix_pardiso](matrix_pardiso.md)).

Minimal against full. The default solver gives the same results in both binaries. They differ when the
iterative solver fails on a system, for example a model with an unsupported rigid body mode: the full binary
retries with SuperLU and then with the band LU, the minimal binary has the band LU only, and the run stops
with `Error with Lapack direct solver.` when LAPACK rejects that band matrix. Use the full binary for such
models, or constrain the rigid body mode.

Fast BLAS. `scripts/fetch_openblas.sh` fetches OpenBLAS (BSD) into `external-downloads/openblas-runtime`. Its
`libblas.so.3` and `liblapack.so.3` replace the reference libraries at run time, without a rebuild:

```
LD_LIBRARY_PATH=external-downloads/openblas-runtime:external-downloads/numlib-runtime build/tochnog-full model.dat
```

Intel oneMKL PARDISO, private builds. `scripts/fetch_mkl.sh` fetches the oneMKL runtime into
`external-downloads/mkl-2026.2.2` (a wheel of about 230 MB). A build with

```
TN_SOLVERS=superlu,suitesparse,amgcl,mkl_pardiso TN_BIN=tochnog-mkl scripts/build_safe.sh --clean
```

solves `-matrix_pardiso` with PARDISO. The binary does not link the library: it opens `libmkl_rt.so.3` when
it runs, in one thread, from the directory given at build time or from `TN_MKL_LIB_DIR`. The oneMKL license is
proprietary and does not allow redistribution under the GPL, so such a binary is for private use; it is never
produced by `auto` or by `full`.

## Differences with the Professional version

- The Professional ships one binary with its solvers built in, PARDISO among them. In the GNU the optional
  solvers are a build choice, and the default solver stays the iterative Bi-CG. Ids: `SOLVER-SUITESPARSE` and
  `SOLVER-DEFAULT`, see [DIVERGENCES-PROFESSIONAL.md](../DIVERGENCES-PROFESSIONAL.md).
- Intel oneMKL PARDISO, the library behind `-matrix_pardiso` of the Professional, is proprietary and is not
  part of any distributed GNU binary; only a private build can include it. Id: `SOLVER-DEFAULT`, see
  [DIVERGENCES-PROFESSIONAL.md](../DIVERGENCES-PROFESSIONAL.md).

## See also

- [solver](solver.md)
- [matrix_pardiso](matrix_pardiso.md)
- [matrix_cholmod_umfpack](matrix_cholmod_umfpack.md)
- [matrix_amgcl](matrix_amgcl.md)
- [linear_solver_interface](linear_solver_interface.md)
- [solver_bicg_band_width](solver_bicg_band_width.md)

## History

- The build-time solver selection, the two variants `build/tochnog-minimal` and `build/tochnog-full`, the
  AMGCL type and the private oneMKL PARDISO build were added on 2026-12-08 (F6).
- The SuiteSparse types were added on 2026-12-07, the SuperLU route on 2026-10-10 (F4 T9).
