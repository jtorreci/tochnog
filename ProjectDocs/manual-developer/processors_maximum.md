# processors_maximum — developer

## Implementation

- Record `PROCESSORS_MAXIMUM` (INTEGER, data_length 1, `no_index`;
  `database.cc` after `OPTIONS_PROCESSORS`, enum after `OPTIONS_PROCESSORS`
  in `tochnog.h` / `tochnog-mod.h`).
- `top()` (`top.cc`), where `OPTIONS_PROCESSORS` is resolved: when no
  `OPTIONS_PROCESSORS` record exists (the `processors` alias and the
  `TOCHNOG_OPTIONS_PROCESSORS` environment variable, stored as the record
  by `miscel.cc`, both create it), `processors_maximum -yes` sets
  `number_processors = available_processors()`. The existing clamps
  follow: `MTHREAD` (64) and one thread with `group_user_umat`; the value
  is stored back in `OPTIONS_PROCESSORS`.
- `available_processors()` (`top.cc`): `CPU_COUNT` of
  `sched_getaffinity()`, fallback `sysconf(_SC_NPROCESSORS_ONLN)`, at
  least 1.

## Hardcoded parameters

- Default `-yes` (= Professional), `top()`: `processors_maximum = -YES`
  before the optional record is read (F6 2026-12-07; `-NO` before).

## Threading defects found

- `force_point_calculate()` ran inside `parallel_new_dof_before()`, which
  `parallel_sys_routine()` runs once per thread: the point load was added
  `nthread` times (disx 8 instead of 2 on 4 threads) and raced on
  `NODE_RHSIDE`. It now runs serially in `top()` before both
  `parallel_sys_routine( &parallel_new_dof_before )` calls. Test
  `force_point_threads1` (`options_processors 4`).
- F6 multithread correctness (2026-12-07): the per-node discrete
  records, the support-edge output, contact, `post_point` and the debug
  routine stack; see [multithread_correctness](multithread_correctness.md).

## Default flip (F6, 2026-12-07)

The thread overhead that kept the default at `-no` is gone: persistent
pool (`sysposix.cc`, 9f9e87c) and serial Bi-CG CSR products below
200 000 matrix entries (`so_bicg.cc`, a8c90d5); see
[multithread_correctness](multithread_correctness.md). With the default
every suite input runs on all CPUs; one test is pinned to `processors 1`:
`materi_plasti_maximum_iterations_default1` (examp16 copy, non-converged
plastic points; node 26 sigyy -237309 / -225129 / -201897 on 1 / 2 / 16
threads until C187, 2026-12-14; -201625 on 1 thread since, with the yield
tolerance relative to the stress).

## Pending

- `processors_used` output record not written.
- `element_loop()` still allocates `nthread` copies of the nodal arrays
  per sweep.
- `processors` / `options_processors` in the initialisation part (before
  `end_initia`) is silently ignored; it is read only in the data part.
