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

## Pending

- `syssgi.cc` (legacy SGI build) has no serial-call guard in
  `parallel_sys_next_of_loop()`; a direct `parallel_contact()` call there
  would get a stale block (BACKLOG C158).

- `element_loop()` per-thread nodal buffers are still allocated and
  zeroed per sweep (serial memset, minor next to the pool cost); the
  `processors_maximum -yes` default (PROC-MAX) is next.
- Nested calls are not supported: a `parallel_sys_routine()` call from
  inside a worker waits for itself. The only path found is `exit_tn()`
  (miscel.cc) running `post()` when `post_stale` is set, reached from the
  1D configuration errors in elasti.cc / plasti_i.cc inside the element
  loop (needs `control_post_apply -no`); the old create/join code spawned
  nested threads there, also racy. A recursion guard that runs the
  routine serially in the calling worker would remove it.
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
- Wake-up cost: a spin-then-block wait or running block 0 on the main
  thread would cut the small-model overhead (the latter changes the
  thread that runs block 0, not the split).
- `NODE_INERTIA` VERSION_NEW written in the parallel region: an
  allocation there aborts with one or more threads alike (not a thread
  difference).
