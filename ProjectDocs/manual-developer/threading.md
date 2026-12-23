# threading — developer

**Status:** complete

The rules for code that runs in the worker pool. The canonical backend is
`sysposix.cc`; `sysother.cc` and `syssgi.cc` keep the same five-function
interface for the serial and the legacy fork builds. This page states the
contract a routine must respect; the lifecycle of the pool and the audit of the
thread-local state live in [worker_state](worker_state.md), and the evidence
that one and N threads agree lives in
[multithread_correctness](multithread_correctness.md).

## The dispatch mechanism

A routine that has to run in parallel is a function `void f(void)` dispatched
with `parallel_sys_routine(&f)`. All five calls are declared in `tochnog.h` and
implemented in the selected system backend.

`parallel_sys_routine(routine)` in `sysposix.cc` first handles a nested call
from a worker by running the routine inline under `serial_depth`; the section
on serial calls below describes that path. An outer dispatch instead:

1. obtains the run's pool with `pool_for()`, then sets `ini.parallel_active = 1`
   and `worker.inext = -1` on the calling thread's `tn::RunContext`;
2. reads `OPTIONS_PROCESSORS` with `db_get()`, clamps it to at least 1 and to
   `MTHREAD` (`constexpr long int`, 64 in `tochnog.h`);
3. creates the missing workers of the pool (`pool_for()` allocates the
   `tn::WorkerState::Pool` on first use; missing `std::thread` objects are
   created with `pool_worker()` as their entry point);
4. publishes `routine`, the captured `tn::RunContext *`, the number of workers
   `nrun` and the countdown `remaining`, bumps the generation, wakes the
   workers and waits until `remaining == 0`.

On this outer path the calling thread does not execute the routine. The routine
runs exactly once on each of the `nthread` workers, so a run with one processor
still executes it on a worker thread. Each worker installs the captured context
with a `tn::RunScope` for the duration of the call; the pool's mutex, condition
variables and thread objects belong to the run, not to the process.

Inside the routine, work is claimed with

```
parallel_sys_next_of_loop( next_of_loop, max_loop, nloop, ithread );
```

`parallel_sys_next_of_loop()` in `sysposix.cc` re-reads `OPTIONS_PROCESSORS`,
takes the shared data lock, increments `WorkerState::inext` and fills
`next_of_loop[0 .. nloop-1]` with the indices of one fixed block of
`nloop = 1 + max_loop/nthread` items. `ithread` is the block number. Two calls
in one dispatch therefore hand out disjoint blocks, and the partition does not
depend on timing.

Called outside a dispatch (`ini.parallel_active == 0`, which is how a
`parallel_*` function is run serially by a direct call) or with `serial_depth`
above zero, `parallel_sys_next_of_loop()` returns the whole range
`0 .. max_loop` and `ithread = 0`. The item split is part of the output
contract: the same routine at the same thread count always assigns the same
items to the same block.

`parallel_sys_lock()` and `parallel_sys_unlock()` are the only lock pair; see
below. `parallel_sys_initialize()` in `sysposix.cc` is empty because every
mutex is a C++ object created together with the pool; the serial backend
`sysother.cc` uses it to write `OPTIONS_PROCESSORS = 1`.

## The `parallel_*` routines

Every routine that may be passed to `parallel_sys_routine()` carries the
`parallel_` prefix. One entry per file:

| Routine | File | What it sweeps |
|---|---|---|
| `parallel_element_loop` | `elem.cc` | the element assembly, dispatched from `element_loop()` |
| `parallel_new_dof_before` | `dof.cc` | the per-node preparation before the nodal solve |
| `parallel_new_dof_diagonal` | `dof.cc` | the diagonal pass of the nodal update, after the solve |
| `parallel_geometry` | `geometry.cc` | the geometry search over the mesh |
| `parallel_calcul_node` | `calcul.cc` | the nodal post-calculation |
| `parallel_post_node` | `post.cc` | the per-node post-processing pass |
| `parallel_post_point` | `post.cc` | the element search that locates the `post_point` element |
| `parallel_map_element` | `map.cc` | the element mapping sweep, dispatched from `new_mesh.cc` |
| `parallel_map_node` | `map.cc` | the node mapping sweep, dispatched from `new_mesh.cc` |
| `parallel_contact` | `contact.cc` | the contact pass; called serially, see below |
| `parallel_solve_iterative_bicg_csr` | `so_bicg.cc` | the CSR block products of the Bi-CG solver (`static` in that file) |
| `parallel_solve_iterative_bicg_element` | `so_bicg.cc` | the element-by-element Bi-CG products |

`parallel_solve_iterative_bicg_csr` is the inner dispatch of the CSR solver;
`bicg_csr_build()` decides through `bicg_csr_parallel` and
`BICG_CSR_PARALLEL_NNZ` whether the product calls wake the pool at all.

## Per-thread state

A worker thread keeps its thread-local storage across dispatches for the whole
life of the pool. Anything kept there either carries nothing between calls or
is invalidated by the run generation.

- `sysposix.cc` declares two `thread_local` values of the backend itself:
  `in_worker`, set by `pool_worker()` on the worker thread, and `serial_depth`,
  the nesting counter of an inline nested dispatch.
- `run_context.h` declares `tn::detail::active` (the installed
  `tn::RunContext *`) and `tn::data_locked` (the context whose data mutex this
  thread holds) as `inline thread_local`. `tn::RunScope` saves and restores the
  previous pointer, including on exception unwinding.
- `worker_state.h` defines `tn::RunCache<T>`: a value plus the run generation
  it was filled for. `current(generation)` value-initializes the value when the
  generation differs and returns it. `geometry.cc` uses it for
  `geometry_exclude_depth`, `mesh.cc` for the gravity time/dimension range
  cache and `miscel.cc` for `RecoveryFitCache`. It works on a calling thread
  that outlives its context as well as on a pool worker.
- `plasti_i.cc` keeps one `PlasticThreadState` per thread as a `thread_local
  std::unique_ptr` (`plastic_state`) stamped with `plastic_generation`. The
  accessor `plastic_thread_state()` destroys and rebuilds it when
  `tn::current_run().worker.generation` changes; the macros `vector_plasti`,
  `countv`, `ischem`, `camclay_incr`, `tskh_ai_pl`, `tskh_std_pl`, `vari` and
  `errorc` forward to it, so the constitutive call sites are unchanged.
- The C translation unit `hypo.c` keeps its carried state in `__thread`
  variables. `hypoplas.cc` passes `tn::current_run().worker.generation` to
  `hypo_set_run()` before it writes the switches of the current integration
  point; on a new generation that function clears the substepping, void-ratio,
  Niemunis and ISA switches, the post-step values and the step pointers. No
  C++ type or context pointer crosses that boundary.
- `polynom.cc` keeps the per-element stress-recovery switches and
  `materi_ip_stress_current` with its validity flag `thread_local`; `pol()`,
  `elem()` and `materi()` rewrite them before every read within the same call.
  `initia.cc` keeps the debug stacks `swit_element_stack`, `swit_node_stack`
  and `swit_routine_stack` in thread-local storage because `set_swit()` in
  `miscel.cc` would otherwise concatenate strings from every element thread.

## Per-run state

Everything shared between workers is a member of `tn::RunContext`, reached
through `tn::current_run()`:

- `tn::WorkerState` (`worker_state.h`) owns `pool`, the `data_mutex`, the
  partition counter `inext`, the run `generation` and the shared stress-recovery
  switches of `polynom.cc`.
- `tn::InitState` (`init_state.h`) carries `parallel_active`, which the
  dispatcher sets and which `db()` and `parallel_sys_next_of_loop()` read.
- `tn::SerialState` (`serial_state.h`) carries the grouped state of the serial
  control flow and of the post-calculation, for example the step bookkeeping
  and the boundary right-hand-side snapshot of `top.cc`, or the `post_calcul`
  modifiers that `calculate()` sets and the parallel node loop only reads.

`WorkerState` is the last member of `tn::RunContext`, so its destructor runs
first; see [run_context](run_context.md) for the destruction order.

## The shared data lock

`parallel_sys_lock()` in `sysposix.cc` locks `tn::current_run().worker.data_mutex`
and stores the owning context in `tn::data_locked`. `parallel_sys_unlock()`
clears `tn::data_locked` and normally unlocks the *recorded* context, not the
context that happens to be active, so a nested run cannot release the wrong
mutex. The backend retains a fallback to the active context when no owner was
recorded.

The lock protects shared run state that a worker reads, modifies and writes
back. No other synchronization exists inside a routine, so any read-modify-write
of a record, vector or counter that another worker can touch has to be inside
the pair:

- `area.cc` reads `node_support_edge_normal_force`, adds the support force of
  its element and writes the record back. The elements sharing a node can be in
  different threads, and `element_loop()` in `elem.cc` re-zeroes the record
  before the threads start.
- `elem.cc` writes the group matrix records (`GROUP_MATRIX_VALUES`,
  `GROUP_MATRIX_SECOND_VALUES`, `GROUP_MATRIX_UNKNOWNS`) under `options_matrix_group`.
- `post.cc` keeps the lowest matching element and the accumulated
  `post_node_result` under the lock.
- `stress.cc` increments the plastic non-convergence counter and keeps the
  lowest element that hit the iteration cap.
- `tendon.cc` writes `ELEMENT_TENDON_STRAIN` and `ELEMENT_TENDON_STRESS`.
- `general.cc` accumulates the inertia shares into `inertia_summed_acc` and
  `node_inertia_materi`.

The lock is taken for the few statements of the update, never across the
element computation. `parallel_sys_next_of_loop()` takes it for the `inext`
increment, which is the only place the partition counter is touched.

## What must not be written inside a parallel region

- **Database allocation.** `db()` in `database.cc` grows `max_index` and the
  `int_data`/`dbl_data` vectors of a record when a new index appears. That path
  checks `ini.parallel_active` and stops the run with "Data is allocated in a
  parallel loop." Two workers would otherwise resize the same `std::vector` and
  interleave the index bookkeeping. Allocate before the dispatch, or write
  through `db_put()` only at indices that already exist.
- **Growing a shared vector.** `resize`, `assign` and `push_back` on a vector
  owned by `tn::RunContext` are read-modify-write on the vector header; two
  workers reallocate concurrently and one write is lost. Either size the vector
  before the dispatch (as `element_loop()` does for `node_inertia_materi`) or
  grow it under the data lock (as `post.cc` does for `post_node_result`).
- **Printing.** `pri()` writes to the shared standard output with no ordering
  between workers, so the line order of a parallel routine depends on thread
  arrival. This is why `scripts/output_baseline.sh` compares standard output
  only when `TN_BASELINE_PROCESSORS=1`.
- **Changing a global flag.** `ini.parallel_active`, `worker.inext` and the
  thread `serial_depth` are read by every worker through `db()` and
  `parallel_sys_next_of_loop()`. The dispatcher owns them, and a routine has no
  barrier at which a worker could change them safely.

A result that is only order-dependent must be made deterministic, not locked:
`parallel_post_point()` keeps the lowest element number, and the per-thread
reductions are merged in thread order.

## Serial calls inside a parallel region

`parallel_contact()` is named like a parallel routine but is called directly
from `top.cc` (`parallel_contact()`), outside any dispatch. Because
`ini.parallel_active` is 0, the `parallel_sys_next_of_loop()` inside it hands
the whole range to the calling thread. The pass has to stay serial: a contacter
reads the `NODE_RHSIDE` contributions of the earlier contacters, so the result
depends on the order in which they run.

A nested `parallel_sys_routine()` call from inside a worker runs the routine
inline in that worker: `pool_worker()` sets `in_worker`, and
`parallel_sys_routine()` then increments `serial_depth`, calls the routine
directly and restores the depth (also on the exception path). While
`serial_depth` is above zero, `parallel_sys_next_of_loop()` gives that thread
the whole range. The nested call cannot queue work for the pool, because the
outer dispatch is waiting for `remaining == 0` and this worker would be waiting
for itself. The other workers of the outer call keep running, and the nested
routine therefore still has to respect the lock rules above. The error stop
that reaches `post()` from `elasti.cc` takes this path.

## Failure path

Throw-mode workers report a failure after the dispatch has been collected, so
the output does not depend on which worker failed first:

1. `pool_worker()` catches the exception, releases the worker's data lock with
   `parallel_sys_unlock()` when `tn::data_locked` is set (a legacy
   lock/unlock pair interrupted by the throw would otherwise stay held),
   stores the first exception in `state.failure` and decrements `remaining`.
2. Every scheduled worker still finishes; the dispatching thread then rethrows
   the saved exception.
3. The `catch` of `parallel_sys_routine()` calls
   `tn::stop_worker_pool(worker)`, which sets `stopping`, wakes every worker and
   joins every joinable thread, and resets `ini.parallel_active`; then it
   rethrows. A later dispatch builds a new pool.
4. On normal or exceptional destruction `WorkerState::~WorkerState()` in
   `run_context.cc` calls `tn::stop_worker_pool()` before the other members of
   `tn::RunContext` are destroyed, so no worker outlives the database.
5. If a fatal escaped on the calling thread while it held the data lock,
   `tn::release_caller_data_lock()` in `run_context.cc` releases it at the
   `run_main` boundary.

In the default `exit_process` error mode a throwing worker calls
`std::terminate()` instead. The complete status and diagnostics contract is in
[error_path](error_path.md); the pool lifetime in [worker_state](worker_state.md);
the measured one-against-N-thread equivalence in
[multithread_correctness](multithread_correctness.md).

## Verification

`tests/unit/run_context_test.cc` and `tests/unit/worker_state_test.cc` cover
dispatch with one and four workers, nested worker dispatch, pool join on normal
and exceptional teardown and pool reuse after a failed dispatch.
`tests/unit/error_path_test.cc` covers a worker failure while the calling
thread holds the data lock and the propagation of a nested worker failure. The
validation suite checks `pool_nested_exit_error1` in `validation-suite/test-2026`
(four workers, expected error) and runs `mesh_activate_gravity_threads1` thirty
times on four threads, which is the regression guard for a `thread_local` cache
being made process-wide again.

## History

This page was written for the developer manual to state the worker-pool rules
of the current tree.
