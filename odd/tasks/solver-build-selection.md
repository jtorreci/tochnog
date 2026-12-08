# solver-build-selection

Objective: let the user choose at build time which linear solvers go into the binary (`TN_SOLVERS`), ship a minimal and a full binary, and add AMGCL, OpenBLAS and an off-by-default MKL PARDISO; then the thread sweep (C159).
Branch: dev/solver-interface. Delivery: ask-on-risk. Test runner: `scripts/build_safe.sh --clean` (suite checks) + omen corpus A/B.

## Specs

- S1 "quitamos tochnog-mod.h y reajustamos AGENTS.MD".
- S2 "me gustaría que el entregable pudiera estar preparado para todos los solvers y que el usuario decidiese cuáles compila (quizá con un flag en el makefile [...])" / "Vamos con TN_SOLVERS. Nos plantearemos CMake más adelante."
  - Assumption (proposed and accepted): Bi-CG and LAPACK band LU are always compiled (Professional default and the fallback of the others); `TN_SOLVERS=auto` takes what is installed; a requested solver that is missing stops the build with a clear message; an input asking for a solver that is not compiled stops with an error naming the build to use.
- S3 "Podríamos generar un binario con un solver y otro con todos para poder elegir".
  - Assumption: `tochnog` (minimal: Bi-CG + band LU) and `tochnog-full` (every available solver).
- S4 "Tiramos con AMGCL y el barrido de hilos?" (AMGCL backend; thread sweep C159 on omen with every solver).
- S5 "¿vamos a meter openblas?" (optional BLAS, assumption: `TN_BLAS=reference|openblas`, built without root).
- S6 "Pro usa Pardiso [...] lo digo por probarlo aquí si podemos, no ofrecerlo en el código ni en el ejecutable, pero sí tener el flag en el make (desactivado) por si algún usuario quiere incorporarlo".
  - Assumption: Intel oneMKL PARDISO (ISSL, no fee), never in `auto` nor in `tochnog-full`; only an explicit `TN_SOLVERS=...,mkl_pardiso` build; the binary is then for private use (not GPL-redistributable).

## Tasks

- T1 S1 inline — done bea2ddb (amended: the first commit 4a24aa7 missed the deletion).
- T2 S2,S3 inline — done (commit below): TN_SOLVERS in build_safe.sh, make minimal/full, SuperLU optional (-DSUPERLU_USE=0), build_variants.sh, check_skip; corpus A/B pending (omen r4).
- T3 S5 inline — scripts/fetch_openblas.sh done (run-time drop-in, no TN_BLAS needed); timing pending (omen bench3).
- T4 S4 inline — done (commit below): AmgclSolver, fetch_amgcl.sh, matrix_amgcl1 / matrix_amgcl_unsymmetric1; corpus + timing pending (omen r4 / bench3).
- T5 S6 inline — done (commit below): MklPardisoSolver via dlopen, fetch_mkl.sh, explicit TN_SOLVERS only; corpus pending (omen r4).
- T6 S4 inline — thread sweep C159 on omen.

## Log

- L1 (2026-12-08) "¿qué pasa con GROUP_MATERI_PLASTI_TENSION_NORM? ¿POR QUÉ tenemos un tochnog-mod.h?¿va a ser sostenible? Tiramos con AMGCL y el barrido de hilos? con los solvers, me gustaría que el entregable pudiera estar preparado para todos los solvers y que el usuario decidiese cuáles compila (quizá con un flag en el makefile o con cmake para ver si están disponibles). Podríamos generar un binario con un solver y otro con todos para poder elegir"
- L2 (2026-12-08) "quitamos tochnog-mod.h y reajustamos AGENTS.MD. Vamos con TN_SOLVERS. Nos plantearemos CMake más adelante. ¿vamos a meter openblas? Pro usa Pardiso ¿su licencia privativa es gratuita o de pago? lo digo por probarlo aquí si podemos, no ofrecerlo en el código ni en el ejecutable, pero sí tener el flag en el make (desactivado) por si algún usuario quiere incorporarlo"
- L3 T1 done 4a24aa7: tochnog-mod.h was included by nothing and did not compile; sync comments removed from tochnog.h; AGENTS.md now states the append-before-LAST_DUMMY rule.
- L4 Licensing: oneMKL (PARDISO included) is under the Intel Simplified Software License, free, no royalties (intel.com oneMKL license FAQ). Panua PARDISO (the Basel/Lugano original) is a separate commercial product; terms not verified.
- L5 T2: minimal build first failed to compile (so_suplu.c included slu_util.h outside the SuperLU condition); then 18 checks needed SuperLU: the 15 print_gid option tests have singular meshes where the Bi-CG breaks down and only the SuperLU retry (so.cc solve_superlu_retry) solves them. Owner-visible consequence: the minimal binary is not equivalent on singular models; documented, checks SKIP there.
- L6 T3: Debian libopenblas0-pthread ships drop-in libblas.so.3 / liblapack.so.3: OpenBLAS is a run-time LD_LIBRARY_PATH choice, no build flag needed.
- L7 T4: AMGCL 1.5.1 (MIT) header-only without Boost; converges on the unsymmetric velocity-stress system of mesh_activate_gravity_time1 without fallback. Suite full 1733 OK.
- L8 T5: oneMKL 2026.2.2 PyPI wheel (ISSL, LICENSE.txt checked: use and redistribution of the unmodified binary allowed, no fee). dlopen with RTLD_LOCAL keeps the MKL BLAS/LAPACK off the other solvers; libmkl_sequential needs libm from the host. MKL build 1732 OK / 1 SKIP.
