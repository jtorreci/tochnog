# Solver and derived-cache state (P3.6)

## Scope and access

`solver_state.h` declares `tn::SolverState`; `RunContext` owns it as `solver`. The implementation follows the
P3.6 row of [the P3 plan](p3_database_plan.md): solver state and derived caches that used to have process lifetime
are fresh for each context. Production code reaches them through `tn::current_run().solver` and function-local
references. There are no static references or pointers bound to context members during static initialization.

The substructures follow source-file ownership: `so`, `bicg`, `linear`, `mpc`, `map`, `group`, `rotate`, and
`safety_slip`. Member declarations carry the former static initializers, including zero/null initialization,
`solve_zero_diagonal = EPS_MAT`, `bicg_csr_nblock = 1`, MPC elimination bounds `-1`, `map_cache_max = -1`, and
`group_data_frozen_apply = -YES`. `SolverState` is not copyable because its substructures own raw allocations and
optional third-party handles.

This stage does not make concurrent runs valid and does not replace the serialized `RunGuard`. It prepares fresh
state for sequential in-process runs; the full lifecycle remains P3.8 work.

## Moved-state inventory

| Source | Members moved into `tn::SolverState` |
|---|---|
| `so.cc` | `so.solve_solution`; zero-diagonal value, flag vector, capture step, and `solve_any_previous`; sticky PARDISO/SuperLU, SuiteSparse, AMGCL, MKL PARDISO, and SuperLU-retry failure flags; `warned_pardiso`, `warned_pardiso_bicg`, and `warned_dense`. The `EPS_MAT` definition moved with the zero-diagonal default. |
| `so_bicg.cc` | `bicg.d1`, `d2`, `p`, `Ad1_thread`, `Ad2_thread`, `p_thread`, and `residue_thread`; CG selection, breakdown flag and its two diagnostics; CSR enabled/parallel switches, row/column/value/diagonal/right-hand-side arrays, output aliases, and block count. |
| `so_linear.cc` | `linear.ss_state` when `TN_SUITESPARSE` is enabled: matrix pattern, CHOLMOD common/factor, UMFPACK symbolic handle, start flag, and sticky CHOLMOD rejection; the two SuiteSparse announcement flags, the AMGCL announcement, and the MKL PARDISO announcement. |
| `mpc.cc` | `mpc.mpc_tie_*` arrays, capacities, elimination range, and mark map; `mpc_applied` and its size/capacity; `mpc_value_applied`; `mpc_tie_solve_nlocal`; the once-per-run `mesh_truss_distribute_mpc_done` guard. |
| `map.cc` | `map.map_cache_*` old-mesh arrays and maximum index; `map.conv_ip_rules`, including the `ConvIpRule` type used by the Delaunay interpolation cache. |
| `group.cc` | `group.control_input_birth_time` and length; `dependency_time_set` and `dependency_time`; `group_data_frozen`, its cached apply switch, and maximum dependency index. |
| `rotate3d.cc` | `rotate.rotate3d_given`, `r3_label`, `r3_svm`, input and executable paths, the complete `r3s` sweep value (including `on_axis`), and `r3_geometry_next`. The `Rotate3dSweep` type lives with this state. |
| `safety_slip.cc` | `safety_slip.safety_slip_nzone` and `safety_slip_zones`; the zone record type lives with the state so destruction can release every owned grid. |

The former `extern solve_iterative_bicg_breakdown` declaration was removed from `tochnog.h`; its remaining consumers
are `so.cc` and `so_bicg.cc`, both in this unit.

## Ownership and invalidation

- **Direct/PETSc solution.** `PetscSolver::~PetscSolver()` still deletes and nulls `solve_solution` at the existing
  point. `SoState` deletes it only if it remains owned when the context ends.
- **BiCG.** The main and per-worker `d1`/`d2`/`p`/`*_thread` pointers and the CSR `Ad1`/`Ad2`/`p_tmp`/`residue`
  members are non-owning views of local vectors or current output arrays. They are never deleted by `BicgState`.
  The existing assignments and final nulling are unchanged. `bicg_csr_build()` and `bicg_csr_free()` retain their
  call sites and reset behavior. `BicgState` destroys only the five owned CSR allocations that remain at run end.
  Worker partitioning, block-to-thread assignment, CSR row traversal, and the later thread-index summation order
  are unchanged.
- **SuiteSparse.** Pattern changes still call `forget_analysis()` and use `cholmod_l_free_factor()` /
  `umfpack_dl_free_symbolic()` exactly where they did before. CHOLMOD rejection still frees the factor immediately.
  At context destruction, remaining factor/symbolic handles are released with those same library routines and a
  started CHOLMOD common is finished with `cholmod_l_finish()`. These are run-end releases, not new process-exit
  handlers. Numeric UMFPACK handles and CHOLMOD solve results keep their existing per-call releases.
- **MPC.** `mpc_tie_map_clear()` keeps its complete delete/null/reset sequence and all existing calls from
  `mpc_node_apply()`. `MpcState` releases any remaining tie arrays and `mpc_applied` at run end. Per-pass applied
  lists retain their existing clearing points and order.
- **Map.** `map_cache_free()` remains the invalidation operation, is still called first by `map_cache_build()`, and
  deletes/nulls all seven arrays before setting `map_cache_max = -1`. `MapState` releases a still-built map at run
  end. `conv_ip_rules` uses vector RAII.
- **Group.** `GroupState` releases a remaining birth-time array. `get_group_data_freeze(1)` and
  `get_group_data_freeze(0)` are unchanged and retain the existing freeze/unfreeze pairing; no new guard changes
  exception or call order. The dependency-time override is set and unset at the same statements as before.
- **Rotation and safety slip.** Rotation uses value/vector members. The existing safety-slip cleanup still deletes
  every active zone grid and then the zone array. If a run ends while that array is still owned, `SafetySlipState`
  performs the same nested releases; a null zone pointer prevents a second release after the existing cleanup.

## Deferred and process-level state

- `solve_control_start` remains a global in `so.cc`: it is declared `extern` and written by `top.cc`, which is outside
  this unit's allowed surfaces. It must move only together with that consumer.
- The MKL `dlopen` handle and PARDISO function pointers in `MklPardisoSolver::solve()` remain function-static process
  resources. As before, there is no `dlclose()` at run or process exit. Only the announcement moved into the run.
- PETSc/MPI process initialization and finalization in `tn.cc` are unchanged. SuperLU, LAPACK, AMGCL, and other local
  backend workspaces keep their existing owners and release points.
- Immutable entity/modifier/load tables in `rotate3d.cc`, numerical constants, and record tables remain immutable
  static data. `thread_local` worker scratch is outside P3.6 and was not touched.

## Focused tests and remaining proof

`tests/unit/solver_state_test.cc` checks every fresh-state group and verifies that changes in one `RunContext` leave
another at its defaults. Through public entry points it also clears an MPC tie map twice with `mpc_node_apply()` in
`mpc_apply=-no` mode and builds, frees, and rebuilds the map cache with a two-node bar. It is auto-discovered by
`scripts/unit_tests.sh` and links with the ordinary build objects.

The factory orchestrator runs the unit suite, buffer audit, optional-backend compile variants, and byte-identical
quick/full gates. Syntax checks alone do not establish numerical identity, optional-backend correctness, or full
sequential reentrancy.
