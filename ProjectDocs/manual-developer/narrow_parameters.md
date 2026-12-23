# Narrow explicit parameters (P3.9)

Five per-element leaf routines in `polynom.cc`, `group.cc`, and `miscel.cc`
now receive their run state explicitly. Their callers pass `tn::InitState&`
or `tn::SolverState&`; the routines no longer look up that state through
`tn::current_run()`. This is a small P3.9 slice, not a repository-wide
signature migration.

The refactoring keeps database access, evaluation order, floating-point
operations, output bytes, messages, and exit statuses unchanged. Functions
that orchestrate a step, own complicated cache lifetimes, or would require a
broad call-site sweep remain on the context access path.

## Review method

The inventory below comes from a static review of the three source files and
their callers. Call frequency is inferred from the call chain; no runtime
profile was taken. `current_run()`, `active_run()`, and run-state aliases were
included. None of the three files calls `current_database()` directly: their
`db_*` calls still resolve the active database through the existing database
API.

### `polynom.cc`

| Function | State used | Callers and inferred frequency | Decision |
|---|---|---|---|
| `worker_stress_recovery_absolute` | `WorkerState` | `general.cc`, `materi.cc`, `dof.cc`, `top.cc`, and `post.cc` through its macro; per element/integration-point assembly | Keep. The macro call sites span several modules; changing this accessor would be a broad sweep. |
| `worker_stress_recovery_post_pass` | `WorkerState` | `top.cc`, `materi.cc`, and `elem.cc` through its macro; per element pass | Keep for the same macro/call-site boundary. |
| `worker_materi_ip_stress` | `WorkerState` | `elem.cc`, `materi.cc`, and `calcul_force.cc`; per element/integration point | Keep. This is a storage accessor with many macro callers, not a narrow numerical leaf. |
| `worker_materi_ip_stress_npoint` | `WorkerState` | `elem.cc`, `materi.cc`, and `calcul_force.cc`; per element/integration point | Keep with the other worker storage accessors. |
| `worker_materi_ip_stress_nelem` | `WorkerState` | `elem.cc`, `materi.cc`, and `calcul_force.cc`; per element/integration point | Keep with the other worker storage accessors. |
| `pol_iso_points` | `InitState::ndim` | `map.cc`; per mapped element after `pol()` | Keep. Its thread-local quadrature source requires a full `pol()` setup for an isolated public-interface check, and its call frequency is limited to mapping. |
| `pol` | `InitState` and database records | Element integration and the serial `element_intpnt_set()` pass; per element | Keep. It is the main non-leaf quadrature routine, not a small parameter-conversion candidate. |
| `element_intpnt_supported` | `InitState::ndim` | `element_intpnt_set()`, `data.cc`, `map.cc`, and `mesh_remove.cc`; per element | **Pass `InitState&`.** Small pure classification leaf with four bounded call sites. |
| `element_intpnt_interface` | `InitState::ndim` | `element_intpnt_set()`; per interface element | Keep. It is file-static and coupled to interface shape/integration helpers; changing it would not improve a public seam. |
| `element_intpnt_set` | `InitState` | Step-start integration-record generation; once per step, looping over elements | Keep. It orchestrates database reads/writes and calls `pol()`. |

### `group.cc`

| Function | State used | Callers and inferred frequency | Decision |
|---|---|---|---|
| `element_recovery_birth_control_input` | `SolverState::group` | `input.cc`; once for each control-input-added element | **Pass `SolverState&`.** Small storage-growth leaf; the test can directly prove which state owns the allocation. |
| `element_recovery_birth` | `SolverState::group` | `general.cc` and `materi.cc`; per element/step | Keep. It is not a leaf: it calls group-time and mesh-activation routines as well as the database. |
| `get_group_data_freeze` | `SolverState::group` | `elem.cc`; twice around each element loop | Keep. It is loop orchestration, not a per-element or per-integration-point leaf. |
| `get_group_data` | `InitState` and `SolverState::group` | Data consumers during element integration; per integration point | Keep. This large non-leaf combines dependency evaluation, database access, and distribution handling; two explicit states would be a separate focused change. |
| `group_materi_plasti_boundary_evaluate` | `InitState` dof layout | `elem.cc`; per element | **Pass `InitState&`.** Bounded hot-path classification leaf with one caller. |
| `element_print_group_data_values_calculate` | `InitState` and `SolverState::group` | Step-start print preparation; once per step, looping over elements | Keep. It is a database/output orchestrator and calls `get_group_data()`. |

### `miscel.cc`

| Function | State used | Callers and inferred frequency | Decision |
|---|---|---|---|
| `element_middle_radius_set` | `InitState` | Mesh/postprocessing setup; per operation, looping over elements | Keep. It is a database orchestration routine, not a hot leaf. |
| `element_volume_set` | `InitState::ndim` (the 2D area still follows the context, see the section below) | `delete.cc` and `refine_l.cc`; per element | **Pass `InitState&`.** Small geometry leaf with bounded external callers. |
| `get_element_matrix_unknowns` | `InitState::npuknwn` | `so.cc` and `so_bicg.cc`; per element matrix assembly | **Pass `InitState&`.** Hot indexed-data leaf with a small, explicit state dependency. |
| `sri_active` | `InitState` material switches | `pol()` and `materi.cc`; per element | Keep. It combines many switches and database predicates and is coupled to both integration and material assembly. |
| `recovery_tensor_npol` | `InitState::ndim` | `recovery_fit_kind()`; per recovery-cache classification | Keep. It is file-static and part of the coupled recovery implementation. |
| `recovery_fit_kind` | `InitState::ndim` | `recovery_fit_factor()`; per element/cache classification | Keep. It is file-static, calls other recovery helpers, and is tested only through the full recovery path. |
| `recovery_fit_shape` | `InitState::ndim` | `recovery_fit_build()`; per recovery-cache build | Keep. A coupled static numerical helper, not a separate public leaf seam. |
| `recovery_fit_build` | `InitState::ndim` | `recovery_fit_factor()`; per recovery-cache build | Keep. It calls `recovery_fit_shape()` and contains floating-point inversion order that this slice must not disturb. |
| `recovery_fit_factor` | `InitState` and `WorkerState::generation` | Stress recovery; per integration point | Keep. It is a non-leaf cache manager with generation and coordinate-invalidation lifetime rules. |
| `element_dof_interface_set` | `InitState` | `element_dof_nodal_set()`; per interface element at step end | Keep. File-static, database-heavy, and not a leaf. |
| `element_dof_nodal_set` | `InitState` | Step-end element-dof output; once per step, looping over elements | Keep. It orchestrates output generation and numerical recovery. |
| `exit_tn` | `InitState` | Normal calculation boundary; once per run | Keep. Lifecycle boundary, outside the hot-leaf goal. |
| `exit_gid_geometry_fill` | `InitState` | Error GiD print; once per error, looping over nodes | Keep. Error-path database orchestration. |
| `exit_gid_geometry_ready` | `InitState` | Error GiD print; once per readiness check, looping over nodes | Keep. Error-path predicate with database traversal. |
| `exit_gid_error_print` | `InitState` and `PrintState` through `active_run()` | Fatal/error boundary; once per error | Keep. Nullable context and handler lifetime are intentional. |
| `exit_tn_on_error` | `InitState` | Fatal/error boundary; once per error | Keep. Lifecycle, locking, and snapshot orchestration must remain unchanged. |

## Explicit interfaces and call sites

| Function | New leading parameter | Updated callers |
|---|---|---|
| `element_intpnt_supported` | `tn::InitState &ini` | `polynom.cc`, `data.cc`, `map.cc`, `mesh_remove.cc` |
| `element_volume_set` | `tn::InitState &ini` | `delete.cc`, `refine_l.cc` |
| `get_element_matrix_unknowns` | `tn::InitState &ini` | `so.cc`, `so_bicg.cc` |
| `group_materi_plasti_boundary_evaluate` | `tn::InitState &ini` | `elem.cc` |
| `element_recovery_birth_control_input` | `tn::SolverState &solver` | `input.cc` |

`tochnog.h` forward-declares `tn::InitState` and `tn::SolverState` for these
declarations. `GroupState` is nested inside `SolverState`, so the birth-input
routine takes `SolverState&` and immediately aliases `solver.group`; this
avoids including the recursive `solver_state.h`/`tochnog.h` headers in one
another. The other four routines operate directly on their `ini` parameter.
Only call-site arguments changed outside the three reviewed modules.

## Residual context access in `element_volume_set`

`element_volume_set()` selects its branch with the explicit `ini.ndim`, but
the 2D branch still computes the area through `triangle_area()`
(`math.cc`), which reads `ini.ndim` from the active context (`math.cc:1099`).
The 1D branch (`array_distance()`) and the 3D branch
(`tetrahedron_volume()`) are pure and follow the explicit dimension.

The consequence is bounded and known: with an explicit state whose dimension
differs from the active one, the branch follows the explicit state and the 2D
area follows the context. Every production caller passes the context's own
state (`delete.cc` and `refine_l.cc` pass `tn::current_run().init` or an
alias of it), so the values, the messages and the output bytes do not change.

`triangle_area()` is not converted here: `math.cc` belongs to team B in this
wave, and giving it an explicit dimension would be the repository-wide
signature sweep that this milestone excludes. The residual is a known
dependency of one function, documented here and pinned by
`tests/unit/p3_narrow_params_test.cc`.

## P5 text building in `set_swit`

The incoming `routine` name is now held in a `std::string`. `std::memcpy`
copies `routine_name.c_str()`, including its terminating NUL, into the
existing `swit_routine_stack[0]` storage. For every input that fit the old
`char[MCHAR]` destination, these are the same bytes; there is no numeric
formatting or new truncation rule.

The backward stack shift remains:

```cpp
strcpy( swit_routine_stack[i+1], swit_routine_stack[i] );
```

That operation is storage population between two existing fixed buffers, not
construction of new text. The stack is a `thread_local char[MSTACK][MCHAR]`
owned and cleared in `initia.cc`; converting that storage to `std::string`
would require state-layout edits outside this unit and would affect unrelated
initialization and diagnostic code. This is the documented `char[]` exception
for the second site. `MCHAR` and `MSTACK` remain fixed limits.

`tests/unit/p3_narrow_params_test.cc` pins the bytes of the conversion: the
name with its terminating NUL, the stack shift, the repeated name, the
maximum length name compared byte by byte with the former `strcpy()`, and the
element and node stacks.

## Focused tests and verification status

`tests/unit/p3_narrow_params_test.cc` calls every changed public function. It
compares results obtained with the active context's state and with another
explicit state, then changes the active state to prove that the function still
uses the reference supplied by its caller. The cases cover:

- dimensional element-support classification;
- triangle volume and the branch that the explicit dimension selects, with a
  conflicting active dimension;
- matrix-unknown indices with conflicting `npuknwn` values;
- plastic-wall classification with conflicting velocity layouts; and
- birth-time allocation/growth in the explicit `SolverState`, leaving the
  active context's birth storage untouched;
- the P5 text building of `set_swit()`: the stored name with its terminating
  NUL, the stack shift, the repeated name, the maximum length name compared
  byte by byte with the former `strcpy()`, and the element and node stacks.

Tester round 1 (2026-12-23) repaired the database setup of the test (the
record lengths follow the active state, so the dimensions are set before
`db_initialize()`, and the run-time length of `GROUP_MATRIX_UNKNOWNS` is
declared the way `top.cc` declares it), replaced the volume case with the
branch selection described above, and added the `set_swit()` case. The test
builds and passes with 16 checks against the objects of the quick gate
`w7-team-a-q1`, and the whole `tests/unit` suite passes with it.

The test was also mutation-checked: turning each of the five converted
routines back to the context lookup, and breaking the `set_swit()` copy, makes
the test fail in every case. The mutations are not committed; they ran in the
tester scratch directory.

The gate `w7-team-a-f1` (full, commit `0eeea95f`) failed at the build step:
the unit test of the coder round did not build its database state correctly
and stopped the suite with `Length too small of : group_matrix_unknowns`
followed by a failing check on the volume. The report is
`~/dev/tochnog-factory/reports/w7-team-a-f1.txt`. The repaired test removes
that failure; the next full gate has to confirm it on the committed state.

## Pending work and Professional differences

The static recovery helpers, `get_group_data()`, worker-storage accessors,
and lifecycle routines retain context access for the reasons above. Any
future conversion should be a separately reviewed slice with direct or
characterization tests appropriate to its cache and call lifetime.

This is an internal GNU refactoring. It introduces no difference with the
Professional version and no user-facing syntax or behavior change.
