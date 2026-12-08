# F6 — multithread correctness (then thread pool, then PROC-MAX)

Objective: multithreaded runs give the single-thread results, so that
`processors_maximum` can default to `-yes` (DIVERGENCES PROC-MAX, BACKLOG
C92). Branch `dev/f6-threads` (from `dev/user-manual` 17bc465). Delivery:
ask-on-risk. Test runner: `scripts/build_safe.sh --clean` plus 1-vs-N
thread A/B runs (`options_processors N`).

## Specs

- S1. Owner (2026-12-07): "dale, arrancamos F6 por la correctitud multihilo".
  Scope of this phase: correctness only (no thread pool, no default flip).
- S2. Acceptance (BACKLOG C92, 2026-11-02): "F6 must make them equal to the
  single-thread results before `processors_maximum` can default to `-yes`".
  Measured as: the final `.dbs` of a run with `options_processors 4` equals
  the 1-thread `.dbs` to round-off (owner L5: equal to 1 thread up to round-off; round-off amplified by
  singular / near-collapse / adaptive-step models is accepted) on the corpus
  (Professional test/other, sfnet, test-2026, test-2014); no abort.
- S3. Known hazards to fix (C92 review of 1a4cb7d): `parallel_contact`
  calls `area_node_dataitem()` once per thread (unlocked whole-mesh
  database writes, possible "Data is allocated in a parallel loop" abort);
  `parallel_new_dof_before` PUTs `NODE_INERTIA` (VERSION_NEW) inside the
  parallel region; `parallel_post_node` re-partitions through the shared
  `inext` counter.
- S4. Known failing inputs (omen `mt_runs`, 1 vs 4 threads):
  `interface_patch`, `patch1` (signal 6); > 1 % off: `force2`, `incnav5`,
  `ground11_phreatic_level`, `distri3`, `ground6`, `force4`, `ground4`,
  `excavate1`, `ground8`, `mohr_coul_direct4`, `bimet1`, `matrix3`,
  `ground11_nonsaturated`, `taylor3`, `examp16`, `examp17`, `examp18`;
  test-2026 `reduced_*`, `spring_oblique_free1`.

- S5. Owner (2026-12-07): "anota en documentación el issue de syssgi y vamos
  con el pool". Persistent thread pool instead of create/join per
  `parallel_sys_routine()` call; results identical to the same thread
  count before the pool (same work split).

- S6. Owner (2026-12-07): "si, podemos hacerlo así, pero del Bi-CG ya hablamos
  hace tiempo. ¿no tenemos un solver mejor y más actual?¿o el bi-cg es la
  alternativa correcta? si lo es, vamos con lo que dices". Bi-CG CSR products
  of small matrices run serially (bit-identical to the pooled run at the same
  thread count).
- S7. Owner (2026-12-07): "sí, ya podemos cambiarlo. De todas formas, la
  convergencia es en entrada y salida. El solver puede cambiar sin
  problema." `processors_maximum` default `-yes` (PROC-MAX).

## Tasks

| id | specs | route | status | evidence |
|---|---|---|---|---|
| T1 | S3, S4 | delegated (mapping trigger: explorer) | done | map in L2 |
| T2 | S4 | inline | done | scratch f6/ab.sh + cmp2.py + diff1.py; sweeps L3, L4 |
| T3 | S2-S4 | inline | done (99c6ba7) | L6 |
| T5 | S5 | inline | done | 9f9e87c; L8, L9 |
| T6 | S6 | inline | done (a8c90d5) | so_bicg.cc threshold; L13-L15 |
| T7 | S7 | inline | done (c6640b8) | top.cc default; L16 |
| T4 | S2 | inline (local, no omen) | done | L3, L4, L6: full corpus 1 vs 4 local (1932 inputs), only round-off amplification left |

## Log

- L1 (2026-12-07) Owner: "dale, arrancamos F6 por la correctitud multihilo".
- L2 (2026-12-07) Explorer map: threads = parallel_sys_routine (sysposix.cc:64), fixed blocks per ithread (sysposix.cc:40); element loop per-thread nodal buffers merged in thread order (elem.cc:96-125, deterministic per nthread, round-off vs 1 thread). Real hazards, none seen in the corpus yet: area_node_dataitem() run by every thread in parallel_contact (contact.cc:141); contacter NODE_L/RHSIDE unlocked vs target locked (contact.cc:636-720); support-edge accumulation with static s_last_element (area.cc:522, 1852-1861); NODE_INERTIA VERSION_NEW PUT in parallel_new_dof_before (dof.cc:146, allocation abort risk); parallel_post_point unlocked post_found test (post.cc:457, element choice on shared faces); set_swit strcpy on the global routine stack (miscel.cc:255-266). Order-only: element-loop merge, BiCG reductions, contact target / post_node_result under lock in arrival order.
- L3 (2026-12-07) Local sweep, base 17bc465, 1 vs 4 threads, Pro test/other + test-2026 + sfnet (1558 dirs): no abort; rc differs only in materi_plasti_maximum_iterations_default1 (0 / 1), ground11_phreatic_level (4 threads > 60 s, = in 130 s), cylinder_buckle (1 thread > 60 s). Beyond 1e-6: the GiD probe family (14 tests, element_truss_strain): singular model (truss_beam rotation free, SuperLU fallback; 1-thread itself changes with condif off) - not a race; post_calcul_static_pressure1: safety ratio 1/~0 = 1.29e16 at node 11 or 12; examp16 (and materi_plasti_maximum_iterations_default1): Mohr-Coulomb footing near collapse, 1 vs 4 identical up to t 0.05, 1e-8 at 0.2, 4 % at 0.6 (round-off growth); beam3d 1.5e-5 (iterative solver tolerance), ground11_phreatic_level (adaptive steps), incnav5 / examp10 / taylor3 / examp17 rc 1 both. patch1 / mohr_coul_direct4: near-zero increments (abs 1e-12). Conclusion so far: no corpus difference is a race; all are thread-count round-off amplified.
- L4 (2026-12-07) test-2014 sweep (374 dirs): one real race, `node_force_inertia` (1 quad4, node_mass + node_inertia + node_force, dynamic): 4 threads give node 4 disy -0.0199 vs -0.0595 (factor 3), node_inertia differs - the parallel_new_dof_before path (L2 hazard dof.cc:146). Others = L3 set plus bimet1 3.5e-5 (post_point_dof, to check against the post_point tie hazard).
- L5 (2026-12-07) Owner: "me vale con igual a 1 thread con un cierto redondeo" (option A: fix the real hazards, make arrival-order accumulations reproducible; no bit-identity across thread counts).
- L6 (2026-12-07) Unit 1 fixes: dof.cc per-node clear of node_mass / damping / stiffness (also a 1-thread fix); element_loop zeroes NODE_SUPPORT_EDGE_NORMAL_FORCE before the threads, area.cc adds under the lock (static sweep detection removed); contact called serially (parallel_sys_next_of_loop gives the whole range outside a parallel region; a contacter reads the node_rhside of earlier contacters, contact.cc:604, so a parallel pass cannot equal serial); post_point keeps the lowest element; swit stacks thread_local. NODE_INERTIA allocation hazard: not thread-specific, left. Tests node_mass_per_node_threads1/4, support_edge_normal_force_threads1, contact_both_targets_threads1 (RED base, GREEN). Suite 1719 OK. Differential new vs base 1 thread on 1932 inputs: only node_force_inertia; ground11_phreatic_level ~60 s at the timeout, identical with 300 s. New 1 vs 4 sweep: the L3 round-off set only.
- L7 (2026-12-07) Independent verifier (item 4) on 99c6ba7: no blockers; S1 S3 S4 pass, S2 partial until T4 (corpus A/B on omen needs owner authorization). Probes: 4 new tests + support_edge_normal_freeze1 at N 2/3/4/8 = 1 thread (contact 1e-10 round-off); 6 repeated 4-thread runs identical md5; base vs new 1 thread strict .dbs diff on 13 contact / support-edge inputs: 0 lines (node_force_inertia: the intended change). Advisories: support-edge sum in lock-arrival order (round-off, output only); unlocked read of post_found_element (re-checked under the lock); exit_tn takes the mutex, a db error inside a locked region hangs instead of exiting (pre-existing); syssgi.cc lacks the serial-call guard (legacy SGI build).
- L8 (2026-12-07) Owner: "anota en documentación el issue de syssgi y vamos con el pool" (C158 39ffeaa). Pool in sysposix.cc: workers created on demand, woken per call by a generation counter, the routine still runs once per worker 0..nthread-1 (main thread waits), thread_local state audited (pol() resets the recovery flags, elem() the material point state). Measured under a loaded machine (load 18-21, foreign python jobs): validation1_steady1 (80 el.) 16 threads 264 s -> 48 s (1 thread 22-27 s); 14 400-element plastic quad4 1/4/8 threads 57/35/42 s -> 59/35/31 s; .dbs identical to the pre-pool binary at the same thread count. Small models stay slower with threads (wake-up per call): open point for the default flip.
- L9 (2026-12-07) Pool corpus sweep (4 threads, strict .dbs diff vs pre-pool tochnog_new): equal except mesh_activate1 / print_gid_mesh_activate_gravity1 crashes -> pre-existing race in mesh.cc mesh_activate_gravity_range (static std::vector cache resized from element threads; base 17bc465 crashes too); fixed with thread_local, test mesh_activate_gravity_threads1 x30 (RED 3/40 on tochnog_new, GREEN 0/40). Timeouts were the 60 s limit under load (same rc/.dbs at 400 s). pardiso_bicg_fallback1: TN_PARDISO_SUPERLU_MB 4 -> 16 (2-4 MB aborts in SuperLU intMalloc with the persistent workers' address space). Suite 1720 OK, audit 0. Commit 9f9e87c. Independent verifier launched (item 4).
- L10 (2026-12-07) Independent verifier on 9f9e87c: PASS, no blockers. Pool logic sound (no lost/duplicate wake-ups, late worker creation handled); 120 repeated *threads* runs rc 0 with one .dbs each; 26-input strict A/B at 4 threads identical; mesh_activate_gravity_threads1 pre-pool 1/40 crash, pool 0/100. Advisories documented in the developer manual: nested parallel_sys_routine from exit_tn->post() deadlocks (latent), SuperLU 2-4 MB budget aborts with the pool, pre-existing shared statics.
- L11 (2026-12-07) Owner: "¿podemos lanzar una comprobación / actualización usando el omen con ssh para lanzar las ejecuciones? está descargado y nos permitiría medir sin el ruido de otras aplicaciones". omen (idle, 16 cores, WSL), sequential runs, pre-pool vs pool, TOCHNOG_OPTIONS_PROCESSORS=n; .dbs md5 identical pre-pool/pool at every n. Real time s (pre-pool -> pool): validation1_steady1 n1 17.3/17.1, n2 33.0/26.5, n4 44.9/31.8, n8 90.0/47.9, n16 138.6/82.7; 14 400-el. plastic block n1 38.6/38.4, n2 29.6/28.8, n4 23.2/23.2, n8 20.9/19.2, n16 25.1/21.4; mesh_activate1 n1 24.0/23.4, n2 70.4/60.7, n4 93.2/81.9, n8 198.7/135.4, n16 358.8/241.2. Pool helps, but small/medium models are still 3-10x slower with threads than with one: system time stays high (pool n16: 103 s steady, 319 s mesh_activate1), so the remaining overhead is not thread creation. Must be profiled before the processors_maximum -yes default.
- L12 (2026-12-07) Owner: "si, perfílalo y luego decidimos". No perf/strace on omen or locally (no sudo): scratch-instrumented sysposix.cc (calls, wall, slowest worker, time until the last worker starts, lock contention per routine), run on omen. Result: with n>1 the Bi-CG CSR matvec (so_bicg.cc bicg_csr_sys) calls parallel_sys_routine once per product (n=1 runs it inline): mesh_activate1 615 817 calls, n16 229 s of 244 s, of which 214 s is waiting for the last worker to start (~350 us per call at 16 threads, ~90 us at 4) against ~3 us of work per call; steady 197 790 calls, 75 s of 84 s at n16. The element loop scales (mesh_activate1 15.0/7.1/5.7 s, steady 9.3/4.1/2.9 s, big 20.8/8.4/4.3 s at n 1/4/16). Lock contention negligible. Candidate fixes: run the CSR blocks serially (same block/ithread order, bit-identical) below a work threshold; short spin before the condition wait to cut the wake latency.
- L13 (2026-12-07) Owner: "si, podemos hacerlo así, pero del Bi-CG ya hablamos hace tiempo. ¿no tenemos un solver mejor y más actual?¿o el bi-cg es la alternativa correcta? si lo es, vamos con lo que dices". Solver check on omen (pool binary, 1 thread, default Bi-CG vs `solver -matrix_superlu`): steady 16.5 -> 11.3 s, mact 23.3 -> 17.3 s, big 39.2 -> 33.7 s, results equal to 3e-13 / 3e-16 / 1.2e-10 relative. Bi-CG stays the default (Professional default, convergence target); compiled alternatives: SuperLU, band LU; no ILU/AMG/PARDISO/PETSc.
- L14 (2026-12-07) T6: `BICG_CSR_PARALLEL_NNZ` 200 000 in so_bicg.cc; below it the blocks run serially as `bicg_csr_rows(b, b)`. Calibration build (env override, scratch) on omen, pooled -> serial real s with identical `.dbs` md5: steady (nnz 15 571) n4 32.0 -> 12.2, n16 82.7 -> 12.5; mact (4 768) n4 82.0 -> 16.6, n16 241.9 -> 16.2; big (514 425) n4 22.7 vs 26.3 serial, n16 21.3 vs 24.8 serial (keeps the pool). Local clean build + suite 1720 OK / 0 FALLO, audit 0.
- L15 (2026-12-07) Independent verifier on a8c90d5: PASS, no blockers (block b <-> slot b holds for every nthread: top.cc clamps to MTHREAD before the pool, nloop is 1; sysother forces 1 block; bicg_csr_parallel cannot be read stale; same floating-point order, no FMA in the canonical build). Advisories: OPTIONS_PROCESSORS read three times per solve (pre-existing); threshold hardcoded, documented in the developer manual.
- L16 (2026-12-07) Owner: "sí, ya podemos cambiarlo. De todas formas, la convergencia es en entrada y salida. El solver puede cambiar sin problema. los que has comentado, ¿nos ofrecen alguna ventaja clara? ¿podríamos tener el código de modo que fuera más o menos "agnóstico" ante el solver y que fuera configurable?" T7: default flipped in top.cc. Full suite on all 16 CPUs: one failure, materi_plasti_maximum_iterations_default1 (target node 26 sigyy -237309 +-2000: -225129 on 2 threads, -214300 on 4, -201897 on 16; non-converged Mohr-Coulomb points, round-off amplification of L3), pinned to `processors 1` (must be in the data part: before end_initia it is silently ignored, noted in the developer manual). Solver-agnostic design question answered separately (no code).
