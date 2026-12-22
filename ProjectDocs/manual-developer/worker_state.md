# Worker and material scratch state (P3.5)

## Pool ownership and destruction

`worker_state.h` declares `tn::WorkerState`; `RunContext` owns it as `worker`. It is the last context member, so C++
destroys it before the solver, print, serial, input and database members. `WorkerState::~WorkerState()` calls the
backend's `stop_worker_pool()` and only then releases the integration-point stress arrays.

The canonical `sysposix.cc` backend creates `WorkerState::Pool` on the first dispatch. The pool, its mutexes,
condition variables and `std::thread` objects have context lifetime, not process lifetime. A dispatch installs the
owning `RunScope` on each participating worker exactly as before. Destruction sets `stopping`, wakes every worker and
joins every joinable thread before deleting the pool. A fresh context therefore gets fresh worker TLS. `sysother.cc`
has a no-op stop function and keeps its serial callback buildable; its loop counter is also in `WorkerState`.

A throw-mode worker failure is still reported only after all scheduled workers finish. A failing worker releases its
data lock, the dispatcher rethrows the saved exception, and the failed pool is stopped and deleted. A later dispatch
creates a new pool, preserving the existing same-context recovery contract. The data mutex and `inext` are per run.
Default `tn::fatal()` still calls `std::exit`; the CLI does not unwind a live context and keeps its exit status.

## Run generation and cache invalidation

`next_run_generation()` uses an atomic counter and the member initializer of `WorkerState::generation` gives every
context a distinct nonzero id. No run reset rewrites this id. `tn::RunCache<T>` holds a TLS value and the last id:
`current(id)` value-initializes the value before returning it when the id differs. This works on a calling thread that
survives its context as well as on worker threads.

The plastic model objects need reconstruction rather than ordinary value assignment. `plasti_i.cc` keeps one lazy
`PlasticThreadState` per thread. A generation change destroys the old object and constructs a new one. Field order is
unchanged: vectors and scheme, Camclay, AI TSKH, standard TSKH, `vari`, model registration, then `errorc`. Registration
immediately after `vari` preserves the original Camclay/AI/standard pointer order and occurs before `errorc` is used.
The TLS owns this object; it is not a pointer into `RunContext`.

## Plan 2.5 classification

Class **(a)** is overwritten or guarded before every observable read and stays TLS. Class **(b)** carries information
between uses and has run invalidation. Class **(c)** is shared run state and is owned by `WorkerState`.

| Source and state | Class | Evidence and mechanism |
|---|---|---|
| `initia.cc`: `swit_element_stack`, `swit_node_stack` | (a) | `set_swit()` in `miscel.cc` assigns both on every call, including `-1`, before the diagnostic snapshot reads them. |
| `initia.cc`: `swit_routine_stack` | (b) | It is a diagnostic history. Existing `initialize()` clears every slot on the calling thread; fresh pool threads start with empty slots. No declaration was touched in team A's file. |
| `polynom.cc`: `stress_recovery_gauss`, `stress_recovery_lobatto`, `stress_recovery_reduced_iso`, `lumped_hrz_active`, `lumped_hrz_weight` | (a) | `pol()` clears the switches before selecting a rule and writes the weights before setting the HRZ switch. Consumers read them only for that element's completed `pol()` call. |
| `polynom.cc`: `pol_method_used`, `pol_iso_used` | (a) | `pol()` clears the method and each selected branch fills the point coordinates. `element_intpnt_set()` and `pol_iso_points()` read the result of their own immediately preceding `pol()` call. |
| `polynom.cc`: `stress_recovery_absolute`, `stress_recovery_post_pass` | (c) | These switches are written by serial control/general code and read by several workers. They are `WorkerState` values; reference-returning accessors in `polynom.cc` and the legacy-name macros in `tochnog.h` leave external call sites unchanged. |
| `polynom.cc`: `materi_ip_stress`, `materi_ip_stress_npoint`, `materi_ip_stress_nelem` | (c) | Element-owned slots are shared by workers and post-processing. The pointers and extent moved to `WorkerState`; existing allocation/copy/delete statements still use the same lvalues. Destruction releases a remaining allocation after pool join. |
| `polynom.cc`: `materi_ip_stress_current`, `materi_ip_stress_current_valid` | (a) | `elem()` clears `valid` at every integration point; `materi()` writes all six values before setting it. `groundda.cc` reads the array only when `valid` is set. |
| `geometry.cc`: `geometry_exclude_depth` | (b) | It carries depth across recursive exclusions. `RunCache<int>` keeps that recursion but clears residue left by exceptional unwinding when a surviving calling thread enters another run. |
| `mesh.cc`: gravity `c_min`, `c_max`, `c_time`, `c_dtime`, `c_nel` | (b) | These vectors cache a range by time, timestep and element count. They are members of a TLS `RunCache`; a new generation empties them before the existing hit test. |
| `miscel.cc`: `RecoveryFitCache` | (b) | It carries the current element fit between calls. The existing element/rule/geometry keys are unchanged and a `RunCache` rejects a previous run before those keys are examined. |
| `plasti_i.cc`: `vector_plasti`, `countv`, `ischem`, model objects, `vari`, `errorc` | (b) | Model parameters, scheme and vectors survive constitutive calls. `PlasticThreadState` reconstructs all of them on a generation change, preserving construction and registration order. |
| `hypoplas.cc` / `hypo.c`: substepping, void-ratio, Niemunis and ISA switches/parameters | (a), with (b) bridge reset | `hypoplasticity()` writes or disables each switch before `hypo_()` uses it. The C entry reset also clears them on a new generation, before these writes. |
| `hypo.c`: post-step values, start stresses, step pointers, ISA substep state | (b) | They carry values between `hypo_()`, `sigma_()` and post-processing. `hypo_set_run()` clears every scalar, array and pointer on a generation change. Normal `hypo_()` return also clears the ISA/step pointers. |
| `sysposix.cc`: `data_mutex`, `inext`, pool state | (c) | They define the run's locking, work partition and scheduled workers; all are reached through `WorkerState`. |
| `sysposix.cc`: `data_locked`, `in_worker`, `serial_depth` | (a) | Lock/unlock writes `data_locked`; worker entry writes `in_worker`; nested dispatch increments/decrements `serial_depth` on both normal and exceptional paths. Failed worker handling releases its lock and failed pools are joined. |
| `sysother.cc`: `inext` | (c) | The serial backend's partition counter is per run in `WorkerState`; no pool exists in this backend. |

## C bridge boundary

`hypoplas.cc` passes only `worker.generation` to `extern "C" hypo_set_run(unsigned long)` before writing the current
call's switches. `hypo.c` neither includes C++ headers nor receives a `RunContext` pointer. Its ISA pointers refer to
automatic arrays in `hypoplasticity()` and are nulled before `hypo_()` returns; no pointer into a context crosses or
outlives the call. The invalid-porosity `exit(1)` path is deliberately unchanged and remains P3.8 work.

## Tests and remaining lifecycle work

`tests/unit/worker_state_test.cc` covers fresh defaults, two-context independence, legacy-name access, generation cache
invalidation, thread-exit/join evidence on normal and exceptional destruction, fresh workers in a second context, and a
throw-mode worker failure followed by a successful context. Existing run-context and worker-failure tests retain their
scopes and contracts. The factory gate must compile and run these tests, exercise one/four-worker outputs and run the
buffer audit; syntax checks alone are not functional or byte-identity evidence.

P3.8 still owns direct termination paths, exit-handler registration/teardown and the complete second-run matrix. This
stage does not permit concurrent runs and does not by itself advertise sequential in-process reentrancy.
