# P3 plan: `Database` and run context

Status: **paper only; no implementation or verification run is claimed here**.
The source audit was made at `d550ddda` on 2026-12-22. Line numbers below refer to that tree.
This page plans M15/P3 in `ProjectDocs/MODERNIZATION-MILESTONES.md`; it does not change the frozen C line, record enums, `.dbs`, or any output.

## 1. Contract and audit method

P3 must make a second sequential calculation in one process possible without changing first-run behavior. Every stage keeps the existing command-line messages and exit statuses, dense record layout, record numbering, numerical operation order, file names, and bytes of suite/corpus output. Concurrent calculations are **not** a P3 deliverable.

The audit covered the extern blocks in `tochnog.h`, all 127 production `.cc` files, and the five test/tool `.cc` files. It included namespace-scope variables and function-local `static` variables that survive a call. Automatic locals, function declarations, type definitions, and immutable lookup tables were excluded. Related variables are grouped below only when they have the same owner and lifetime; every cited declaration block is included in full.

Categories:

- **database**: record values, record administration, or run-defined record names;
- **run context**: options, control flags, parser state, output sequences, and serial scratch;
- **per-thread scratch**: state that must be isolated between workers;
- **cache**: derived storage that may live only while its inputs and invalidation rules remain valid;
- **constant table**: immutable data, which must not be copied into each run.

The `tochnog.h` declarations at `tochnog.h:109-114`, `tochnog.h:2133-2344`, `tochnog.h:2825-2828`, `tochnog.h:2982`, and `tochnog.h:3065` are cross-references to definitions below, not additional state. `npoint` in `tochnog.h:2178` is a stale declaration: `pol()` takes it by reference (`polynom.cc:198-202`) and other uses are locals or members; there is no global definition to migrate. `ei_indx` in `tochnog.h:2196` is a second stale `extern`, never used in any `.cc`; both were removed in wave 8.

## 2. State inventory

### 2.1 Database storage and administration

| Source | State | Classification and required lifetime |
|---|---|---|
| `database.cc:32-34` | `dbl_data`, `int_data`, `max_index` | **database.** One dense allocation per record/version; owned by `Database` and destroyed after workers stop. |
| `database.cc:35-45` | `no_index`, `type`, `name`, `external`, `data_length`, `fixed_length`, `data_class`, `data_required`, `print_only`, `version_all`, `db_read` | **database administration.** `db_read` is per-run mutable state. The other fields are initialized by `db_initialize`; move them behind the record-schema interface when P5/P6 makes that table static, without changing values or order. |
| `database.cc:55-58` | `variable_length`, `db_long`, `db_long_int` | **database.** Keep the dense prefix and the separately keyed complete long records. |
| `database.cc:143-155` | `db_name_index`, `db_name_index_ready` | **cache.** Build after names are complete; clear/invalidate whenever the schema is rebuilt. |
| `database.cc:11673-11674` | `calcul_name_input`, `ncalcul_name_input` | **database administration.** Run-defined `post_calcul` names and their numeric codes; fresh for each run. |
| `database.cc:11709`, `database.cc:11794` | `no_name`, `translated` | `no_name` is a **constant table** return value. `translated` is shared **run-context** scratch but can become an automatic local after call/return behavior is pinned. |
| `initia.cc:86-116` | `post_calcul_names`, `post_calcul_names_without_extension` | **database administration.** Names grow during a run; `post_calcul_names_clear()` is existing lifecycle evidence, not a whole-run reset. |

`db_allocate` shows the invariants directly: allocation size is `(1+max)*data_length`, integer slots become `LONG_MIN`, double slots become `DBL_MAX`, and the old prefix is copied (`database.cc:11129-11183`). `db_close` deletes versions through `db_delete` (`database.cc:11268-11278`, `database.cc:11436-11455`); it does not reset the other globals in this inventory.

### 2.2 Initialization, input, and serial run control

| Source | State | Classification and required lifetime |
|---|---|---|
| `initia.cc:25-57` | Complete initialization-switch block from `echo`, `ndim`, and `derivatives` through `find_local_softvar`, `find_nonlocal_weights`, and `nonlocal_first_set` | **run context.** Input-derived switches and material/unknown selection; retain every explicit default. |
| `initia.cc:59-77` | `any_runtime`, `nder`, `npuknwn`, `nuknwn`, `npointmax`, `nprinc`, and the complete dof-offset block from `dam_indx` through `work_indx` | **run context.** Derived unknown layout; reconstruct from each run's input, never inherit it. |
| `initia.cc:79-81` | `data_file`, `data_file_base`, `initialization_names` | **run context.** Input path and initialization record names. |
| `initia.cc:119-142` | `map_version_from/to`, `map_always`; `post_found`, `post_node`, `post_node_length`, `npost_node`, `post_stale`, `post_element_force_stale`, `post_point`, `post_point_dof`, `post_node_result`; `calcul_operat/matrix/ecomplex/vector/scalar_indx/mat_indx/vec_indx`; `geometry_ent`, `nodes_in_geometry`; `parallel_active`, `eigen_active`, `hyper_active`, `timestep_decrease`; `solve_global_local`, `solve_nlocal`, `solve_options_matrix_group`, `solve_b`, `solve_x` | **run context**, with owned buffers becoming RAII members or narrowly scoped cache members. These are operation flags and current post/calculation/solver workspaces, not constants. |
| `initia.cc:149-165` | `options_element_dof`, `element_dof_only`, `tn_print_precision`, `options_nonlocal_softvar`, `check_used`, `check_target`, `check_error`, `check_warning`, `check_nan`, `check_data`, `check_memory`, `check_memory_usage`, `check_memory_usage_result`, `check_solver_eps`, `check_element_shape_factor` | **run context.** User options and diagnostic results. Preserve non-zero defaults such as `-YES` and precision 12. |
| `input.cc:31-54` | `counter_a/b/c/d`; define state and `define_words`, `define_strings`, `define_nstring`; `include_file_stream`, `include_reading`, `input_abaqus_switch_global`; arithmetic/conditional state and buffers; `saved_first_value`, `has_saved_first_value`; `mrange_limit/given`, `mstring_limit/given` | **run context.** One `InputState` per calculation. Streams and allocated token buffers need RAII; parser recursion stays serial. |
| `range.cc:170` | `mrange_run_limit` | **run context.** Effective input limit, distinct from the compiled maximum. |
| `top.cc:36-64` | `step_history_skip`, `step_start_control_entry`, `step_first_of_control`, `timestep_control_entry`, `bounda_rhside_snapshot`, `bounda_rhside_snapshot_max_node` | **run context.** Control-entry flags and the current step's boundary-right-hand-side snapshot. |
| `top.cc:748-759`, `top.cc:1753`, `top.cc:2229` | `first_step_last_icontrol`, `material_state_post_pass`, `warned` | **run context.** First-step bookkeeping, material pass flag, and once-per-run system-call warning. |
| `calcul.cc:62-64` | `calcul_modify_multiply/limit/absolute`, `calcul_modify_factor/lower/upper` | **run context.** Current `post_calcul` item modifiers, read by the parallel node loop. |
| `general.cc:31`, `general.cc:984-991` | `disp_primary_reference`, `groundflow_apply_skip` | **run context.** Auxiliary assembly and transformed-input flags. |
| `extrude.cc:14-25` | `extruded` | **run context.** Once-per-run mesh operation guard. |
| `nonloc.cc:25` | `nonlocal_softvar_stride` | **run context.** Derived record stride. |
| `math.cc:747-770`, `math.cc:776-817` | `iset`, `gset`; `ix1`, `ix2`, `ix3`, `r`, `iff` | **run context.** Shared random-generator sequence and cached normal value. Preserve call order and negative-seed reinitialization; do not split these into independent streams. |

`initialize()` currently clears only file names, calculated names, initialization names, and the routine stack (`initia.cc:168-183`). Most other variables rely on static initialization. That function is therefore not an adequate second-run reset.

### 2.3 Assembly, material, solver, and derived caches

| Source | State | Classification and required lifetime |
|---|---|---|
| `area.cc:143-145` | `sen_freeze_active`, `sen_freeze_last_icontrol`, `sen_freeze_max_node`, `sen_freeze_dis` | **run context.** Frozen support displacement image and capture bookkeeping. |
| `elem.cc:27-33`, `elem.cc:200-203` | `node_nel`, `delete_capture_iteration`, `node_lhside`, `node_rhside`, `node_dof_tmp`; `inertia_summed_on`, `inertia_summed_acc`, `node_inertia_materi_filled`, `node_inertia_materi` | **run context.** Assembly workspaces and inertia accumulation; pointer members become vectors with identical indexing. |
| `calcul_force.cc:2436-2438` | `pef_vel_prev`, `pef_vel_prev_len`, `pef_vel_prev_init` | **cache.** Previous-step velocity snapshot used after version rotation. |
| `data.cc:822-823` | `clone_map`, `clone_map_len` | **cache.** Original-group to cloned-group association for geometry-restricted changes. |
| `group.cc:166-167` | `control_input_birth_time`, `control_input_birth_length` | **cache.** Birth times of elements added by `control_input`. |
| `group.cc:530-531` | `dependency_time_set`, `dependency_time` | **run context.** Evaluation time override outside the element loop. |
| `group.cc:613-614` | `group_data_frozen`, `group_data_frozen_apply`, `group_data_frozen_max_dep` | **cache.** Values frozen around one parallel assembly; preserve freeze/unfreeze pairing on exceptions. |
| `map.cc:38-41` | `map_cache_max`, `map_cache_name/nnol/offset/nodes/coords/centroid/radius` | **cache.** Old-mesh point-location data; `map_cache_free()` (`map.cc:44-54`) defines invalidation. |
| `map.cc:472`, `map.cc:511-528` | `conv_ip_rules` | **cache.** Delaunay rules derived from quadrature points; key and geometry are run-dependent. |
| `mpc.cc:111-137`, `mpc.cc:161`, `mpc.cc:192` | Tie arrays/capacities/ranges, `mpc_applied`, `mpc_value_applied`, `mpc_tie_solve_nlocal` | **cache/run context.** Constraint elimination and per-pass application bookkeeping. `mpc_tie_map_clear()` (`mpc.cc:139-153`) is existing partial cleanup. |
| `post.cc:25-45` | `post_node_in_range`, `post_found_element`, `post_point_search_group/coord/eps` | **run context/cache.** Current post range and deterministic point-search settings/result. |
| `rotate3d.cc:54-58`, `rotate3d.cc:280-282` | `rotate3d_given`, `r3_label`, `r3_svm`, `rotate3d_file`, `rotate3d_program`, `r3s`, `r3_geometry_next` | **run context.** Two-to-three-dimensional continuation state and executable path. |
| `safety_slip.cc:503-504` | `safety_slip_nzone`, `safety_slip_zones` | **run context.** Owned zone/surface graph; destruction must also release nested arrays (`safety_slip.cc:73-78`, `safety_slip.cc:981-983`). |
| `so.cc:56`, `so.cc:69-86` | `solve_solution`; `solve_zero_diagonal`, `solve_zero_diagonal_flag`, `solve_zero_diagonal_capture_step`, `solve_control_start`, `solve_any_previous` | **run context.** Current direct-solver solution and stiffless-dof bookkeeping. |
| `so.cc:411-418`, `so.cc:470` | `solve_pardiso_superlu_failed`, `solve_suitesparse_failed`, `solve_amgcl_failed`, `solve_mkl_pardiso_failed`, `solve_superlu_retry_failed` | **run context.** Sticky fallback decisions described as lasting for the calculation. |
| `so_bicg.cc:23-29` | `d1`, `d2`, `p`, `Ad1_thread`, `Ad2_thread`, `p_thread`, `residue_thread`, `solve_iterative_bicg_use_cg`, `solve_iterative_bicg_breakdown`, `bicg_breakdown_initial_error`, `bicg_breakdown_real_residual` | **run context/per-thread backing storage.** Current iterative system and diagnostics; preserve per-worker partition and summation order. |
| `so_bicg.cc:94-114` | `bicg_csr_on`, CSR arrays, block workspaces, `bicg_csr_nblock`, `bicg_csr_parallel` | **cache.** Current assembled operator; invalidated at every solve and destroyed with the run. |
| `so_linear.cc:340-362` | `ss_state`, including SuiteSparse patterns, factorization handles, and `cholmod_rejected` | **cache.** Matrix analysis is reusable only within the owning run; sticky rejection is per run. Destruction needs library-specific RAII. |
| `stress.cc:58-61` | `plasti_uncon_pass`, `plasti_uncon_pass_element`, `plasti_uncon_steps`, `plasti_uncon_points_max`, `plasti_uncon_element`, `plasti_uncon_cap`, `plasti_uncon_time` | **run context.** End-of-run plastic non-convergence report. |
| `materi.cc:216`, `mpc.cc:2450` | `sri_warning_done`, `done` | **run context.** Once-per-run diagnostic guards. |

Optional third-party state needs an explicit boundary rather than accidental copying into `Database`. The MKL `handle`/function pointers are a process **cache**, but `announced` is run context (`so_linear.cc:725-728`). PETSc/MPI initialization in `tn.cc:88-102` and the process `environ` used at `top.cc:29` remain external process resources. `help` and `out` at `tn.cc:29-30` are PETSc input **constant tables**, not solver results.

### 2.4 Output, diagnostic, and file-sequence state

| Source | State | Classification and required lifetime |
|---|---|---|
| `print_beam_force_moment.cc:169`, `print_db.cc:79`, `print_dl.cc:186`, `print_fr.cc:265`, `print_gm.cc:505-506`, `print_hi.cc:495`, `print_interface_stress.cc:31`, `print_te.cc:44-45`, `print_vt.cc:130` | Beam-force, `.dbs`, dof-line/point, FRD, Gmsh, history, interface-stress, Tecplot, and VTK sequence counters and time/print flags | **run context.** Fresh at run creation, persistent across prints within that run. |
| `print_fr.cc:75-77` | `frd_yes_started`, `frd_yes_counter`, `frd_yes_last_icontrol`, `frd_yes_incr`, `frd_yes_step`, `frd_yes_filename` | **run context.** State of the run's FRD `-yes` file. |
| `print_gi.cc:53-62` | Complete `gid_*` option block, counts, arrays, old-element/MPC pointers, normals, and `gid_time_current` | **run context.** Current GiD print options and owned mapping arrays. Prefer a per-print RAII object where no value survives a print. |
| `print_hi.cc:157-160` | `smooth_buf`, `smooth_count`, `smooth_n`, `smooth_buf_init` | **cache/run context.** Moving-average windows across history prints; preserve ring-buffer order. |
| `print_db.cc:63` | `intpnt_set_active` | **run context.** Exception-safe recursion guard; an RAII guard must restore it on every exit. |
| `print_dx.cc:45`, `print_node.cc:71-72` | `field_names`; `base`, `vind` | **run-context call scratch** today; make automatic containers if no value is observed after return. |
| `data.cc:539` | `print_mesh_dof_done` | **run context.** Once-only mesh-dof print guard. |
| `miscel.cc:1657-1660` | `print_gid_error_file`, `print_gid_error_db_ready` | **run context.** Error-snapshot recursion/readiness flags used by the exit handler. |
| `calcul_force.cc:1011-1012`, `calcul_force.cc:1639-1641` | Two complete `warned_*` sets for section-force diagnostics | **run context.** Warning suppression lasts for one run, not for the process. |
| `so.cc:716`, `so.cc:1311`, `so.cc:1357`, `so_linear.cc:387`, `so_linear.cc:616`, `so_linear.cc:728` | Solver `warned_*` and `announced` flags | **run context.** Keep the first run's message schedule in every fresh run. |

### 2.5 Thread-local state and threading infrastructure

| Source | State | Classification and required lifetime |
|---|---|---|
| `initia.cc:144-146` | `swit_element_stack`, `swit_node_stack`, `swit_routine_stack` | **per-thread scratch.** Diagnostic context for the current element/routine. |
| `polynom.cc:36-51`, `polynom.cc:63-64`, `polynom.cc:106-107` | Stress-recovery flags/weights, `pol_method_used`, `pol_iso_used`, `materi_ip_stress_current`, `materi_ip_stress_current_valid` | **per-thread scratch.** Set by `pol()`/`materi()` for the current element or integration point. |
| `polynom.cc:88-105` | `stress_recovery_absolute`, `stress_recovery_post_pass`, `materi_ip_stress`, `materi_ip_stress_npoint`, `materi_ip_stress_nelem` | **run context.** Shared pass flags and element-owned integration-point stress storage. |
| `geometry.cc:28` | `geometry_exclude_depth` | **per-thread scratch.** Recursion depth guard. |
| `mesh.cc:1581-1582` | `c_min`, `c_max`, `c_time`, `c_dtime`, `c_nel` | **per-thread cache.** Gravity-range results keyed by step and mesh size. |
| `miscel.cc:820` | `RecoveryFitCache cache` | **per-thread cache.** Current element recovery fit; invalidate on geometry/rule changes as now. |
| `plasti_i.cc:223-233` | `vector_plasti`, `countv`, `ischem`, `camclay_incr`, `tskh_ai_pl`, `tskh_std_pl`, `vari`, `errorc` | **per-thread scratch.** Constitutive model objects; retain their construction order (`plasti_i.cc:221-223`). |
| `hypoplas.cc:29-36`, definitions in `hypo.c:25-53` | Hypoplastic switches, pointers, post-step values and ISA parameters | **per-thread scratch/run context bridge.** The C bridge must receive the owning run's values; no pointer may outlive it. |
| `sysposix.cc:30-56` | `data_mutex`, `inext`, `data_locked`, `in_worker`, `serial_depth`, and `pool_state` | **run-context threading infrastructure plus per-thread scratch.** The pool currently has process lifetime (`sysposix.cc:53-56`). |
| `sysother.cc:22` | Legacy `inext` | **run context** in the noncanonical backend; keep it buildable when shared declarations change. |

### 2.6 Diagnostic-only one-shot flags, constants, tests, and empty files

The remaining function-static mutable diagnostics are `warned_pardiso`, `warned_pardiso_bicg`, and `warned_dense` (`so.cc:716`, `so.cc:1311`, `so.cc:1357`), already covered above. No other function-static persistent mutable state was found beyond the cited tables.

Representative **constant tables**, deliberately excluded from run ownership, are the area record lists (`area.cc:33-116`), plasticity constants (`plasti_i.cc:73-82`), calculated-name prefixes (`database.cc:11679-11681`), and Gmsh node-order tables (`print_gm.cc:350-368`). Some legacy arrays lack `const`; their observed read-only use, not spelling alone, determined this classification. Do not make a style-only const sweep during P3.

Test/tool globals do not belong to a solver context: probe buffers (`scripts/keyword_probe.cc:5`), pass/fail counters and test dof arrays (`tests/unit/db_api_test.cc:13,52`, `tests/unit/post_calcul_names_test.cc:11`, `tests/unit/pri_test.cc:11,45`), captured stream state (`tests/unit/pri_test.cc:22-23`), and error-test atomics/thread id/dof arrays (`tests/unit/error_path_test.cc:51-53,122`). Extend these fixtures for lifecycle tests, but do not move their assertions into production state.

The other 81 production `.cc` files contain no persistent mutable global or function-static state in this audit:

`adjust.cc`, `beam.cc`, `bounda.cc`, `change.cc`, `check.cc`, `condif.cc`, `conspr.cc`, `contact.cc`, `crack.cc`, `create.cc`, `damage.cc`, `date.cc`, `delete.cc`, `derived.cc`, `distri.cc`, `dof.cc`, `elasti.cc`, `error.cc`, `failure.cc`, `filter.cc`, `force.cc`, `generate.cc`, `geometry_moving.cc`, `groundda.cc`, `groundfl.cc`, `hyperela.cc`, `incremental.cc`, `integra.cc`, `interface.cc`, `intersec.cc`, `inverse.cc`, `locate.cc`, `macro.cc`, `mat_diff.cc`, `maxwell.cc`, `membrane.cc`, `merge.cc`, `mesh_gid.cc`, `mesh_map.cc`, `mesh_remove.cc`, `new_mesh.cc`, `node.cc`, `order.cc`, `plasti.cc`, `point_el.cc`, `pri.cc`, `print.cc`, `print_cm.cc`, `print_da.cc`, `print_el.cc`, `print_g5.cc`, `print_g6.cc`, `print_gd.cc`, `print_ma.cc`, `print_materi_stress_force.cc`, `print_pl.cc`, `print_rs.cc`, `print_tb.cc`, `print_un.cc`, `project.cc`, `refine_g.cc`, `refine_l.cc`, `remesh.cc`, `renumber.cc`, `repeat.cc`, `restart.cc`, `slide.cc`, `split.cc`, `spring.cc`, `sqlite.cc`, `syssgi.cc`, `tendon.cc`, `time.cc`, `truss.cc`, `unknown.cc`, `user.cc`, `viscoela.cc`, `visconon.cc`, `viscosit.cc`, `volume.cc`, `wave.cc`.

They still consume context through existing APIs; "no state" does not mean "no call-site edits" during migration.

## 3. Target shape

### 3.1 `Database`: value ownership without a format redesign

Use a `tn::Database` object behind the existing free `db_*` API. A suitable storage member is an `MDAT x MVERSION` array of vectors for each value type, plus `max_index`, administration arrays, and the two long-record maps. Do **not** allocate one monolithic `MDAT x max_index` matrix: today's sparsity between record kinds and versions must remain.

The first migration keeps these exact rules:

1. A vector's logical size equals the current `(1+max_index)*data_length`; the existing ten-percent growth heuristic and `MINIMAL`/`MAXIMAL` behavior remain unchanged (`database.cc:11145-11164`).
2. New integer and double elements are `LONG_MIN` and `DBL_MAX`, respectively, and old prefixes are copied without arithmetic or reordering (`database.cc:11166-11183`).
3. `db_int()`/`db_dbl()` return pointers to the same dense slots. Vector reallocation invalidates pointers just as `new[]` replacement does now; no longer pointer lifetime is promised.
4. Long records retain their `(item*MVERSION+version,index)` keys and complete-value vectors (`database.cc:49-58`). Dense prefixes, deletion, copy, and version rotation keep their current relationship.
5. Record enum values/order and `.dbs` serialization are untouched. P5/P6 may provide immutable `RecordSchema`; `Database` references it rather than creating a competing name table. `db_read` and run-defined calculated names stay mutable per run.

After storage is owned, member functions can replace free-function internals incrementally. Public command-line behavior and the existing C++ free API remain stable during the port.

### 3.2 `RunContext` and access path

`tn::RunContext` owns `Database`, `InputState`, dof-layout/options, serial assembly/material/solver state, run-local caches, print state, error policy, the P6 diagnostic output sink, and the worker pool. Substructures are an implementation aid, not new public APIs. Truly immutable tables remain static constexpr data. Process-wide third-party handles are separate only after their run independence is established.

Initially, legacy routines reach the object through `tn::current_run()` and `tn::current_database()`. The active pointer is `thread_local`; an RAII `RunScope` installs/restores it on the calling thread, and each pool dispatch explicitly installs the same context in each worker for the duration of that dispatch. Absence of an active context is a programming error, not permission to create a hidden global run. Later, leaf routines with measurable call frequency or complicated lifetimes receive `Database&`, `InputState&`, or another narrow reference explicitly; do not rewrite every signature in one stage.

A `thread_local` pointer prevents cross-thread pointer races; it does **not** make concurrent runs valid. Working-directory file access, `stdout`/`stderr`, `environ`, system calls, MPI/PETSc, and legacy library state still require a serialized in-process API. Return an unsupported-concurrency error or serialize at the API boundary until those dependencies are redesigned.

### 3.3 Threads, failures, and output

The current pool deliberately leaks process-lifetime storage (`sysposix.cc:45-56`) and workers retain thread-local objects. P3 changes the final ownership model: `RunContext` creates its pool, normal and exceptional teardown stop accepting work, wait for scheduled workers, join them, and only then destroy database/cache/sink members. A fresh run therefore gets fresh worker thread-local state. If pool reuse is optimized later, a barrier must construct/reset every worker's run scratch before any dispatch and prove equivalence; reuse is not the initial contract.

The CLI retains `tn::fatal`'s default `std::exit` behavior and original status (`tn_error.h:20-36`). An embedded run uses throw mode, catches at its boundary, and never lets an exception cross a C ABI. Worker failure still propagates only after other scheduled workers finish and locks are released (`sysposix.cc:64-94`, `sysposix.cc:174-204`). Context teardown is scope-bound so the glibc error handler never references a destroyed run.

P6's sink belongs to `RunContext`; worker output uses the same context and preserves P6's ordering and formatting. Result files are not replaced by a text callback. File streams keep their precision and open/append modes, and print counters remain in `PrintState`. `control_system_call` and spawned 2D-to-3D execution remain process-level operations and are outside any claim of concurrent embedding.

The direct termination paths listed in `ProjectDocs/manual-developer/error_path.md` are prerequisites to a clean embedded return: successful `exit_tn`, `rotate3d_exec`, the two VTK error branches, and invalid porosity in `hypo.c`. The CLI may still exit at its outer boundary; the in-process path must return/throw without running process exit handlers.

## 4. Staged migration

Each row is one team-sized work unit with its own conventional commit(s), developer documentation, focused unit tests, and the factory quick gate. The full gate follows the tester as usual. "Byte gate" means suite and corpus output byte comparison against the frozen C oracle, plus unit tests and `scripts/audit_db_buffers.py`; no stage substitutes sanitizer success for that comparison.

| Stage | Surfaces and change | Required evidence |
|---|---|---|
| **P3.0 Characterization harness** | `tests/unit/`, `validation-suite/test-2026/`, suite registration, and a small in-process lifecycle driver. Pin first-run `.dbs`, output sequence names, RNG, include/define parsing, solver fallback, and worker-failure behavior. No production state moves. | New tests pass against unmodified behavior; quick/full byte gate establishes the comparison fixtures. Tests do not read Git history or a fixed commit. |
| **P3.1 Context shell** | New narrow `run_context.h/.cc`; `tn.cc`, `tn_error.h`, `sysposix.cc`, `sysother.cc`, `syssgi.cc`, and context unit tests. Add `RunContext`, `RunScope`, worker propagation, and serialized API guard while leaving globals in place. | CLI stdout/stderr/status and worker pool tests unchanged; 1- and 4-worker byte gate; no second-run claim yet. |
| **P3.2 Database ownership** | `database.cc`, its narrow storage header, `initia.cc` calculated-name storage, `tochnog.h` declarations, and `tests/unit/db_api_test.cc`. Coordinate with the P5/P6 schema split instead of moving that table twice. | Dense/long-record allocation, copy, deletion, version rotation, sentinel, and name-cache tests; full `.dbs` byte gate and buffer audit. ASan/UBSan focused lifecycle run. |
| **P3.3 Input and dof layout** | `initia.cc`, `input.cc`, `range.cc`, `tochnog.h`, and direct consumers of the moved externs. Introduce `InputState` and run-local options/layout; retain parser call order. | Includes, nested defines, arithmetic/conditionals, `mrange`/`mstring`, Abaqus, unknown layout, and print precision fixtures; full byte gate. A second fresh context is tested here only as an experimental unit, not yet as a supported API. |
| **P3.4 Serial control and assembly state** | `top.cc`, `calcul.cc`, `area.cc`, `elem.cc`, `general.cc`, `calcul_force.cc`, `data.cc`, `extrude.cc`, `nonloc.cc`, `math.cc`, `materi.cc`, `stress.cc`, `post.cc`, and their extern consumers. Move flags, snapshots, RNG, and serial scratch. | Control-repeat/timestep, mesh-change, post-force inertia, support freeze, RNG-sequence, and non-convergence diagnostics; full byte gate at 1 and 4 workers. |
| **P3.5 Worker and material scratch** | `sysposix.cc`, `geometry.cc`, `polynom.cc`, `mesh.cc`, `miscel.cc`, `plasti_i.cc`, `hypoplas.cc`, `hypo.c`, and the C bridge declarations. Preserve construction order and per-worker storage; introduce per-run pool teardown in throw mode first. | Existing nested worker failure/reuse tests, stress recovery, gravity cache, hypoplastic and plastic-material cases; 1/4-worker differential outputs, ASan/UBSan, and failure-then-success lifecycle test. |
| **P3.6 Solver and derived-cache ownership** | `so.cc`, `so_bicg.cc`, `so_linear.cc`, `mpc.cc`, `group.cc`, `map.cc`, `rotate3d.cc`, `safety_slip.cc`, and solver/element extern consumers. Give CSR, MPC, map, constraint, and library handles explicit destruction/invalidation. | Every enabled solver backend and fallback, MPC, remesh/map/convection, rotate, and safety-slip cases; full byte gate, repeated-solve cache tests, ASan/UBSan. Optional backends not built get compile-only variants through the ordinary gate configuration. |
| **P3.7 Print and error-snapshot state** | All state-bearing `print_*.cc` files listed above, `data.cc`, `miscel.cc`, `pri.cc`/the P6 sink interface, and output unit tests. Move counters/windows/options; make recursion guards and short-lived arrays RAII/local. | Compare stdout/stderr and every `.dbs`, `.flavia`, `.vtk`, `.msh`, `.plt`, history, FRD, DX, and sequential file. Exercise error GiD snapshots and duplicate final-print suppression at 1 and 4 workers. |
| **P3.8 Embedded lifecycle closeout** | `tn.cc`, `miscel.cc`, `rotate3d.cc`, `print_vt.cc`, `hypo.c`, `tn_error.h`, `sysposix.cc`, and lifecycle tests. Route embedded termination through the boundary, join the pool on all returning paths, and destroy contexts in reverse dependency order. | Full second-run matrix in section 5, repeated failure/recovery, no live thread/context at destruction, full byte gate and sanitizers. Only after this stage may M19 call the API sequential-reentrant. |
| **P3.9 Narrow explicit parameters** | Small follow-up slices in `polynom.cc`, `miscel.cc`, `group.cc`, solver leaf routines, and hot database consumers; pass narrow references after profiling/review, without a repository-wide signature sweep. | Focused unit tests and the same byte gate after each slice. This is cleanup, not a reason to delay the P3.8 lifecycle result. |

## 5. Second-run acceptance matrix

The supported operation is **fresh `RunContext` per run**. A runner object may be reused, but it constructs and destroys a complete context for each calculation. Do not add a collection of assignments named `reset()` and mistake it for proof. `Database::clear()/initialize()` may be tested separately for reuse of database storage, but a database reset alone is not a run reset.

Use isolated directories with the same input basename so path text does not confound byte comparison. Compare exit status, stdout, stderr, and every generated artifact byte-for-byte with separate frozen-CLI runs. Include:

1. **Same input twice:** fresh context A, destroy, fresh context A; all outputs match, including sequence numbers starting at zero.
2. **A/B/A contamination:** run two materially different inputs then A again. B must change no result, warning suppression, cache, dof layout, RNG stream, or output name of the second A.
3. **Failure then success:** unknown input, a `db_error`, and a nested worker `tn::fatal` each followed by the same valid input. Check exact original failure status/diagnostics, then complete successful output and clean destruction.
4. **Thread matrix:** run the above with `options_processors` 1 and 4. Verify no worker or thread-local object survives context teardown and keep each run's established numerical ordering.
5. **Fresh versus reset components:** two fresh contexts must match; separately, `Database::clear()/initialize()` on one database must match a fresh `Database` for dense and long records. A full run is accepted only with a fresh context, not with partial resets.
6. **Print/state coverage:** include sequential `.dbs`/Gmsh/Tecplot/VTK, history smoothing, GiD error files, solver fallback announcements, plastic warnings, post-force previous velocity, map/MPC caches, and negative-seed RNG reinitialization.

A successful first run, a unit suite, or the absence of a crash is not second-run evidence. All six cases and the normal frozen-output gate are required before M19 exposes sequential reentrancy.

## 6. Risks and detection

| Risk | Why bytes or lifetime can change | Detection and containment |
|---|---|---|
| **Initialization order and defaults** | Globals currently receive static zero initialization plus explicit non-zero defaults; `plasti_i` objects also have order dependencies. Value-initializing a new member can silently change a legacy default or hide construction on a worker. | Copy each initializer verbatim into member declarations/constructor order; construct database, input, solver, pool, and sink explicitly. Run fresh A and A/B/A comparisons. Keep immutable tables out of context construction. |
| **Legacy zero-initialized/uninitialized reads** | Moving from static storage to automatic storage can turn a previously zero read into indeterminate data; adding a zero can instead hide a defect and change behavior elsewhere. | Do not casually "clean up" initialization. Use differential outputs and focused boundary tests. ASan/UBSan do **not** reliably detect uninitialized reads; if available, add a separately configured MemorySanitizer/Valgrind probe rather than claiming ASan coverage. |
| **Vector growth and pointer lifetime** | Incorrect growth changes `max_index`, sentinel activity, `.dbs`, or dangling `db_int`/`db_dbl` pointers. Destroying a context before workers finish creates use-after-free. | Unit-test exact sizes/sentinels/copies and long-record interactions; run buffer audit and ASan. Join workers before member destruction; retain current pointer-invalidation preconditions. |
| **Thread-local residue** | The persistent pool reuses threads and therefore constitutive objects, recovery caches, and diagnostic stacks from the prior run. | Fresh pool per context and join on success/failure; 1/4-worker A/B/A and failure-then-success tests. Any later reused pool needs an explicit all-worker reset barrier and the same proof. |
| **RNG stream changes** | `math.cc` statics are shared across all callers. Making them per-call, per-element, or per-thread changes random sequences; failing to fresh-start them changes the second run. | One run-owned sequence with unchanged call order and negative-seed behavior; assert a known sequence and compare all RNG-using outputs. |
| **Sticky caches and fallback flags** | Solver rejection, announcement, output smoothing, previous velocity, group/map/MPC data, and calculated names can leak or be cleared too early within one run. | Classify invalidation per member; targeted repeated-solve/print/cache tests plus A/B/A. Process caches are allowed only for demonstrably run-independent library handles. |
| **Output sequence and formatting drift** | A counter that starts at one, persists from the previous run, or resets on each print changes file names and append/overwrite decisions. Stream routing can reorder worker diagnostics. | Keep counters in one `PrintState` and P6 formatting/order unchanged. Compare directory manifests and every artifact, not just stdout and final `.dbs`. |
| **Exceptions and recursion guards** | An exception can bypass freeze/unfreeze, `intpnt_set_active`, locks, or output restoration. CLI `std::exit` intentionally does not unwind automatic objects. | Use scoped guards in throw mode without altering CLI exit semantics; test nested worker failure with the data lock, exact status including zero, and subsequent valid run. Keep direct-exit blockers explicit until P3.8. |
| **Process-global resources** | `chdir`-like path behavior, `stdio`, environment, spawned processes, MPI/PETSc, and third-party global settings can mix contexts even with thread-local pointers. | Serialize in-process runs, use isolated workspaces, keep result files separate from the diagnostic sink, and document optional runtime initialization ownership. Do not advertise concurrent contexts. |
| **Memory reuse masking stale state** | Fresh allocation addresses may differ from the C allocator's reuse pattern, exposing latent stale-pointer or missing-initialization bugs. | Repeat under ASan/UBSan and with A/B/A heap perturbation; compare bytes and watch destruction order. Never tune output expectations to a new allocator pattern. |

For sanitizer stages, follow `AGENTS.md`: build with `TN_EXTRA_FLAGS="-fsanitize=address,undefined -fno-omit-frame-pointer -g -O1"` and `TN_MEMLIMIT_KB=unlimited`; do not place ASan/UBSan under `ulimit -v`. Cap with `ASAN_OPTIONS=hard_rss_limit_mb=4000:detect_leaks=0` and retain the normal timeout/job limits. Ordinary Tochnog probes instead use `ulimit -v 4000000`, `timeout`, `LC_ALL=C`, and one job for factory agents. Sanitizers supplement, never replace, quick/full frozen-output gates.

## 7. Non-goals and downstream contract

P3 does not redesign numerical algorithms, convert record enums to `enum class`, change `.dbs`, make all output a Python object model, or promise concurrent/interactively mutable calculations. It also does not require a repository-wide `goto`, const, or explicit-parameter sweep. M19 still chooses the binding technology and public result API; this plan supplies only the owned, sequential, failure-safe lifecycle that such an API needs.
