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
- T7 (A/B finding) inline — done 2a7b3df: assembled solvers run the displacement-primary dynamics; Cuthill-McKee NODE_NODE GET_IF_EXISTS.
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
- L9 omen r4 (2081 inputs): ss3 vs full 0 differences (198 NA = inputs failing in both); full vs min 35 differences, all -matrix_pardiso inputs (SuperLU vs Bi-CG) or the singular print_gid / incnav3 meshes (15 Bi-CG breakdowns); AMGCL fallback 30, MKL fallback 41, MKL used in 1354. Finding: 8 dynamic inputs (pro_other/dynamic1/2/8, control_materi_dynamic_*, contact_both_targets_threads1, spring1_projection1, materi_plasti_maximum_iterations_default1) fail their Professional target_value with AMGCL and MKL; locally dynamic1 gives 0.0937873 with SuperLU, UMFPACK and AMGCL alike, 0.095889 (= target) only with the default Bi-CG: every assembled backend differs on dynamics, pre-existing for SuperLU; cause not yet investigated.
- L10 (2026-12-08) "vamos a ir investigando la diferencia en dinámica mientras termina de correr el paquete"
- L11 Cause: so.cc disp_primary_gate accepted only -MATRIX_ITERATIVE_BICG, so the displacement-primary scheme (Professional map a = 2 w1 - w2) never ran with an assembled solver. Fix: the gate takes superlu / pardiso / cholmod / umfpack / amgcl, and the second solve moved after the dispatch using the solver of the first (row lists stay intact through solve()). RED old full binary 0.0937873 on the three new dynamic_disp_primary_*1 tests; GREEN suite 1736 OK. Local check of the 8 corpus failures: dynamic1/2/8 and control_materi_dynamic_half1/only1 now pass with superlu, umfpack and amgcl. spring1_projection1 was a second defect (NODE_NODE GET on a -spring1 node in the Cuthill-McKee ordering, fixed, test spring1_assembled_solver1, RED observed). contact_both_targets_threads1 / materi_plasti_maximum_iterations_default1: GNU Bi-CG-pinned targets on round-off-sensitive models, not defects.
- L12 omen bench3 (one job each, binaries before 2a7b3df): OpenBLAS (1 thread) vs reference BLAS changes wall time by -8 % to +4 % on steady / big / mact / force11 / large2 with SuperLU, CHOLMOD and UMFPACK (assembly dominates). AMGCL: no gain on these models, slower on big (48.5 s vs 28-33 s direct) and falls back to the Bi-CG on large1 (80.5 s, 1.17 GB) and large2. MKL PARDISO: on par with the direct solvers, large1 31.3 s with 2.33 GB.
- L13 (2026-12-08) omen r5 (2081 inputs, binaries of 2a7b3df: full / minimal / AMGCL / MKL; r4 = binaries before 2a7b3df): r4-full vs r5-full 0 differences in 1883 comparable inputs (198 NA = failing or timing out in both); full vs min identical to r4 (the same 35 -matrix_pardiso / singular inputs, no new one); AMGCL and MKL vs full: the 6 dynamic inputs that failed in r4 (pro_other/dynamic1, dynamic2, dynamic8, control_materi_dynamic_half1, control_materi_dynamic_only1, spring1_projection1) now run (rc 0) and equal full (dynamic1 / dynamic2 / half1 / only1 / spring1_projection1 0.0, dynamic5 / dynamic8 below 1e-7); every other AMGCL / MKL difference and fallback count unchanged from r4. 2a7b3df confirmed on the corpus.
