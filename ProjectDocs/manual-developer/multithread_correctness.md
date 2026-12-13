# multithread_correctness — developer (F6, 2026-12-07)

Goal: a run with `options_processors N` equals the 1-thread run up to
round-off (owner, odd/tasks/f6-multithread.md L5).

## Thread model

`parallel_sys_routine()` (`sysposix.cc`) runs one routine on `nthread`
worker threads and waits for all of them; `parallel_sys_next_of_loop()` gives each call one fixed block of
`1 + max/nthread` items (`ithread` = block). Called OUTSIDE
`parallel_sys_routine()` (`parallel_active` 0) it now gives the whole
range, so a `parallel_*` routine can be run serially by a direct call
(`sysposix.cc`, `sysother.cc`).

## Persistent thread pool (2026-12-07)

`sysposix.cc` used to `pthread_create`/`pthread_join` `nthread` threads per
`parallel_sys_routine()` call (per element sweep, per Bi-CG iteration, per
post point). The workers are now created on demand (ids 0 .. pool_size-1,
`threads[]`) and kept for the whole run:

- `pool_worker()` waits on `pool_work` until `pool_generation` changes, runs
  `pool_routine` when its id < `pool_nrun`, decrements `pool_remaining` and
  signals `pool_done` at zero. `pool_mutex` (separate from the db `mutex`
  of `parallel_sys_lock()`) guards the pool state.
- `parallel_sys_routine()` creates missing workers (each stores the
  generation before its first call in `pool_start_generation[id]`, so a
  late-starting worker still runs that call), publishes the routine,
  bumps the generation, broadcasts and waits for `pool_remaining==0`.
- The main thread does not run the routine, as before: the routine still
  runs exactly once on each of `nthread` threads, the block split of
  `parallel_sys_next_of_loop()` is unchanged, so results are bit-identical
  to the create/join version at the same thread count.
- Fewer threads than the pool size: the extra workers wake and go back to
  waiting. Hardcoded: `MTHREAD` 64 (tochnog.h).
- `thread_local` state now persists across calls in a worker. Audit:
  `pol()` resets the stress recovery and lumped flags on entry, `elem()`
  resets `materi_ip_stress_current_valid`, the recovery fit cache
  (`miscel.cc`) re-reads the geometry on the first call of every element,
  `geometry_exclude_depth` is balanced, the swit stacks are a debug trace.

Measured on a loaded machine (another user's jobs, load 18-21):
validation1_steady1 (80 elements) on 16 threads 264 s -> 48 s, system
time 145 s -> 25 s; a 14 400-element plastic quad4 block on 8 threads
42 s -> 31 s (1 thread 57 s); mesh_activate1 on 4 threads 118 s -> 59 s.
Small models still run slower with threads than with one (a wake-up per
call; the 1-thread run calls the routine on one worker too).

### Bi-CG CSR products below a size threshold (2026-12-07)

A profile on the idle omen machine (scratch-instrumented sysposix.cc:
calls, wall time, slowest worker, time until the last worker starts,
lock contention per routine) showed that with more than one thread the
remaining overhead is the Bi-CG CSR product (`so_bicg.cc`
`bicg_csr_sys`): one `parallel_sys_routine` call per product, ~600 000
calls in mesh_activate1, each with ~3 microseconds of work and a wake-up
of ~90 (4 threads) to ~350 (16 threads) microseconds until the last
worker starts. The element loop scales (14 400-element block 20.8 / 8.4
/ 4.3 s on 1 / 4 / 16 threads); lock contention is negligible.

`bicg_csr_build()` now sets `bicg_csr_parallel` only when the CSR matrix
holds at least `BICG_CSR_PARALLEL_NNZ` (200 000, hardcoded) entries.
Below it `bicg_csr_sys()` runs the blocks one after another on the
calling thread, `bicg_csr_rows( b, b )`: the split
(`bicg_csr_nblock` = threads) and the thread slot of each block are the
pool's (in `parallel_solve_iterative_bicg_csr` `nloop` is 1, so worker b
runs block b), so the result is bit-identical to the pooled run with the
same thread count.

Threshold: one product costs ~2 ns per entry (514 425 entries ~1 ms),
the wake-up ~350 microseconds on 16 threads, i.e. ~175 000 entries.
Measured on omen (real seconds, pooled products -> serial products,
`.dbs` md5 identical in every pair):

| model | nnz | 1 thread | 4 threads | 16 threads |
|---|---|---|---|---|
| validation1_steady1 | 15 571 | 16.9 | 32.0 -> 12.2 | 82.7 -> 12.5 |
| mesh_activate1 (cut) | 4 768 | 23.3 | 82.0 -> 16.6 | 241.9 -> 16.2 |
| 14 400-element block | 514 425 | 38.7 | 22.7 (26.3 serial) | 21.3 (24.8 serial) |

The large block keeps the pooled products (above the threshold).

## Fixes

- `dof.cc` `parallel_new_dof_before()`: `node_mass`, `node_damping`,
  `node_stiffness` cleared per node (they were cleared once per thread and
  `GET_IF_EXISTS` left the previous node's values when a node had no
  record). Also a 1-thread fix.
- `elem.cc` `element_loop()`: zeroes `NODE_SUPPORT_EDGE_NORMAL_FORCE`
  (VERSION_NEW) before the element threads start; `area.cc` adds the
  support force under `parallel_sys_lock()`. The static sweep detection
  (`s_last_element`) and its single-thread warning are gone.
- `top.cc`: `parallel_contact()` called directly (serial) in both places.
  A contacter reads `NODE_RHSIDE` with the contributions of the earlier
  contacters (stick / slip force), so a parallel contact pass cannot equal
  the serial one; contacter writes were also unlocked. As a side effect
  `area_node_dataitem()` runs once instead of once per thread.
- `post.cc` `parallel_post_point()`: keeps the lowest matching element
  (`post_found_element`, reset with `post_found`), the serial choice.
  No dedicated test: `post_point_dof` interpolates the continuous nodal
  dofs, so two elements sharing the face give the same value up to
  round-off; the change makes the choice deterministic.
- `mesh.cc` `mesh_activate_gravity_range()`: the vertical-range cache
  (`std::vector` statics resized on a new record index) is `thread_local`
  (2026-12-07, found by the pool sweep; it also crashed before the pool:
  two element threads resized the same vector, ~1 run in 13 of
  mesh_activate1 on 4 threads died with SIGSEGV or a glibc malloc
  assertion). Each thread computes the same range from the database.
  Test `mesh_activate_gravity_threads1` (30 runs in build_safe.sh).
- `initia.cc`, `tochnog.h`, `tochnog-mod.h`: `swit_routine_stack`,
  `swit_element_stack`, `swit_node_stack` are `thread_local` (`set_swit()`
  copied strings into the shared stack from every element thread).

## Order-only effects (accepted)

- `element_loop()` merges the per-thread nodal buffers in thread order;
  BiCG reductions per thread; `post_node_result` sums under the lock in
  arrival order. Round-off only.

## Verification

- Scratch harness `f6/ab.sh` (1 vs N threads, same binary) and `cmp2.py`
  (max |difference| / max |value| per record name, residual records
  excluded) over Professional test/other, test-2026, sfnet and test-2014.
- Base 17bc465: no abort; real differences only in `node_force_inertia`
  (node_mass leak); the other differences traced to round-off
  amplification (odd log L3).
- Constructed probes for the map hazards: support-edge strip (node 1 0
  instead of -62.5 on 4 threads), two bodies targets of each other (sigxx
  8.34 vs -0.106). Tests RED on the base, GREEN now.
- Pool: strict `.dbs` text diff (timestamps excluded) against the
  pre-pool binary at 4 threads over the whole corpus (1802 inputs): equal
  except mesh_activate1 / print_gid_mesh_activate_gravity1 (the mesh.cc
  race, now fixed, same `.dbs` after the fix) and 60 s timeouts on the
  loaded machine (same rc and `.dbs` with 400 s). ASan + UBSan clean on
  mesh_activate1 on 4 threads.

## C165 / C158 (2026-12-08)

- `sysposix.cc`: `thread_local pool_in_worker` (set by `pool_worker()`)
  and `pool_serial_depth`. A `parallel_sys_routine()` call from a worker
  runs the routine at once in that worker (depth++ / depth--) instead of
  queueing a pool generation it would wait for; while depth > 0,
  `parallel_sys_next_of_loop()` gives that thread the whole range (the
  F6 serial branch). The other workers of the outer call are untouched
  (`parallel_active`, `inext` are not changed). Path: `exit_tn()` ->
  `post()` from `elasti.cc` (1D grahoul) after a `control_post_apply -no`
  step. RED: the old binary hangs (rc 124 under `timeout`); test
  `pool_nested_exit_error1` (4 threads, `expected_error_ok`).
- `syssgi.cc`: the same `!parallel_active` whole-range branch as
  sysposix.cc / sysother.cc in `parallel_sys_next_of_loop()` (C158). Not
  compiled or run: the SGI `m_fork` build has no toolchain here; code
  reading only.

## Pending


- `element_loop()` per-thread nodal buffers are still allocated and
  zeroed per sweep (serial memset, minor next to the pool cost); the
  `processors_maximum -yes` default (PROC-MAX) is next.
- The C165 error exit (below) does not write `post_point_dof`: the nested
  `post()` runs, but the record is missing from the `.dbs` (probe c165,
  1 and 4 threads; cause not traced). Only an input-error path.
- The nested C165 run is serial in one worker but the other workers of
  the outer call keep running (error path only): the nested `post()` may
  race with them on shared data, and it runs with `parallel_active=1`, so
  a database allocation inside it would take the `exit_tn_on_error` path
  (database.cc). Verifier 2026-12-08: 1/2/4/8 threads x 6 runs and a
  40-element variant (5 workers hitting the error at once) all rc 1 with
  identical `.dbs`.
- SuperLU memory guard: with `TN_PARDISO_SUPERLU_MB` at 2-4 MB the pool
  binary aborts inside SuperLU (`intMalloc`, rc 255) instead of falling
  back to the Bi-CG; at 8 MB and more it falls back as before. Likely the
  persistent workers' stacks / malloc arenas use part of that budget (not
  confirmed). The default budget (a fraction of the free room) is not
  affected; `pardiso_bicg_fallback1` runs with 16 MB.
- Pre-existing process-wide statics reached from worker threads (not
  changed by the pool; candidates for the same `thread_local` treatment
  as mesh.cc): random generator state (math.cc), warn-once flags
  (materi.cc, calcul_force.cc), `translated` buffer (database.cc).
- Wake-up cost: the Bi-CG CSR products of small models no longer wake
  the pool (see above). A spin-then-block wait or running block 0 on the
  main thread would still cut the per-call cost of the remaining routines
  and of large models (the latter changes the thread that runs block 0,
  not the split). The threshold does not depend on the thread count; a
  per-machine calibration is not done.
- Solver choice (measured 2026-12-07, omen, 1 thread): `solver
  -matrix_superlu` is faster than the default Bi-CG on these 2D models
  (16.5 -> 11.3 s, 23.3 -> 17.3 s, 39.2 -> 33.7 s; results equal to
  1e-10 relative). The default stays the Bi-CG, the Professional default.
  Preconditioned Krylov methods (ILU, AMG) and PARDISO / PETSc are not
  compiled in.
- `NODE_INERTIA` VERSION_NEW written in the parallel region: an
  allocation there aborts with one or more threads alike (not a thread
  difference).
