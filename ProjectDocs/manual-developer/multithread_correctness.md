# multithread_correctness — developer (F6, 2026-12-07)

Goal: a run with `options_processors N` equals the 1-thread run up to
round-off (owner, odd/tasks/f6-multithread.md L5).

## Thread model (unchanged)

`parallel_sys_routine()` (`sysposix.cc`) starts `nthread` pthreads on one
routine; `parallel_sys_next_of_loop()` gives each call one fixed block of
`1 + max/nthread` items (`ithread` = block). Called OUTSIDE
`parallel_sys_routine()` (`parallel_active` 0) it now gives the whole
range, so a `parallel_*` routine can be run serially by a direct call
(`sysposix.cc`, `sysother.cc`).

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

## Pending

- `syssgi.cc` (legacy SGI build) has no serial-call guard in
  `parallel_sys_next_of_loop()`; a direct `parallel_contact()` call there
  would get a stale block (BACKLOG C158).

- Thread pool and buffers allocated once (performance), then the
  `processors_maximum -yes` default (PROC-MAX).
- `NODE_INERTIA` VERSION_NEW written in the parallel region: an
  allocation there aborts with one or more threads alike (not a thread
  difference).
