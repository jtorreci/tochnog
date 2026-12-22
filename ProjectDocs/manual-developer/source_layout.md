# Source layout

This page records the P1 source-layout refactoring in the C++ port. It changes header locations and the C++
declaration form of compile-time constants without changing solver behavior, record values, or output formats.

## Vendored SuperLU headers

The vendored SuperLU headers used by `so_suplu.c` live in `third_party/superlu/`:

- `slu_Cnames.h`
- `slu_ddefs.h`
- `slu_util.h`
- `supermatrix.h`
- `superlu_enum_consts.h`

Their quoted includes still use the header basenames. `scripts/build_safe.sh` therefore adds
`-I$REPO_DIR/third_party/superlu` to both the main compilation flags and the unit-test compilation flags. The
`makefile` and `makefile - Windows-Mingw64` files add the equivalent `-Ithird_party/superlu` path for direct builds.
This keeps `so_suplu.c` and the headers' internal includes unchanged.

This include path is independent of SuperLU library selection. `SUPERLU_INC` and `SUPERLU_A` in
`scripts/build_safe.sh` continue to select the system or locally built SuperLU library as before. No new external
library or language feature is required.

## Project time header

The project's `time.h` was renamed to `tn_time.h`; its implementation remains `time.cc`. The local include in
`tochnog.h` and `time.cc` now names `tn_time.h`. The class and function declarations are unchanged.

System includes such as `<ctime>` and `<time.h>` retain their standard meaning. In particular, the `<time.h>`
include in `pthread.h` is a system include and was not redirected to the project header.

## Numeric constants

The following `tochnog.h` macros are now `constexpr long int` declarations in the global namespace. Their names,
expressions, and values are unchanged:

```text
MCHAR  MDIM  MNOL  MSTRAIN  MTENDON  MTYPE
MCALCUL_ITEM  MCALCUL_PAIRS  MCALCUL  MCALCUL_START
MRANGE  MMAXWELL  MTHREAD  MAXIMUM_NODE  DATA_ITEM_SIZE
SAFETY_SLIP_MPOINT  NONLOCAL_ITEM_SIZE  MPOINT  MSTRESS_EFF_SLOTS
MUKNWN  MPUKNWN  MPRINC  MBOUNDA  MSTACK  TN_EXIT_STATUS
MDAT  MPC_TIE_MAX_TARGETS  MPC_TIE_TIGHT_NMAX
SRI_SHEAR  SRI_VOLUMETRIC  SRI_LAMBDA
```

`DATA_ITEM_SIZE` is declared immediately before `MCALCUL_START`, whose initializer refers to it. Macro expansion did
not require that order, but a C++ constant initializer does. `MDAT` remains `LAST_DUMMY + DATA_ITEM_SIZE` after the
record enum, so neither record enum values nor database sizing rules change.

`scripts/audit_db_buffers.py` reads both object-like `#define` directives and `constexpr long int` / `constexpr
double` definitions. This keeps values such as `DATA_ITEM_SIZE` available to its buffer-contract calculations after
the conversion; the audit's verdict rules are unchanged.

## Macros intentionally retained

- `TOCHNOG_H` remains the include-guard macro.
- `TN_PRECISION` remains `#define TN_PRECISION tn_print_precision`: it aliases a run-time variable and is not a
  compile-time numeric constant.

None of the converted numeric constants occurs in `#if`, `#ifdef`, `#ifndef`, `#elif`, or `#undef`, so none of them
has to remain a macro for preprocessor evaluation. Constants derived from them in other source files continue to
work through ordinary C++ constant expressions.

## Invariants and pending work

The refactoring does not change record enum definitions or their order, dense database storage, `.dbs` data,
formatting, messages, or exit statuses. There is no user-facing syntax change and no user-manual page is needed.
Later P1 work can convert other numeric constants only after checking their preprocessor use in the same way.
