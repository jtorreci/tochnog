# control_flow — developer

**Status:** complete

This page follows one calculation from the process entry to the end of the run. It names the function
that is called at each step and the module that plugs in there. It describes the current state of the
C++ port; the details of each module are in the pages linked at the end.

![The run of Tochnog from the process entry to the end of the calculation.](fig/control_flow.svg)

## The run at a glance

1. `main()` in `tn.cc` calls `tn::run_main()` in `tn_run.cc`.
2. `tn::run_main()` creates the run context, reads the input file and calls `top()`.
3. `top()` in `top.cc` runs the control loop: one control index after the other.
4. Each control index runs one or more time steps; each time step runs the equilibrium loop.
5. An equilibrium iteration assembles the elements, solves the system and updates the unknowns.
6. When the run ends, `exit_tn()` in `miscel.cc` writes the results and returns the status.

## Entry: `main()` and `tn::run_main()`

`main()` in `tn.cc` does nothing but call `tn::run_main()` and return its status.

`tn::run_main()` in `tn_run.cc` is the boundary of the run. It switches the error handling to the
exception mode for the duration of the call, and it loops: a calculation that asks for the
two-to-three-dimensional continuation (the `control_mesh_rotate` record) throws
`tn::rotate3d_request`, and the loop then starts a fresh, independent run with the generated input
instead of continuing in the same context.

Inside that loop, `run_once()` in `tn_run.cc`:

- acquires `tn::RunGuard`, the process-wide guard that rejects a second concurrent top-level run;
- creates a `tn::RunContext` and installs it with `tn::RunScope`, so every routine of the run reaches
  the state through `tn::current_run()`;
- calls `initialize()` in `initia.cc`, which clears the file names, the calculated names and the
  initialization names of the run;
- derives the input file name from the command line and the base name from it;
- calls `input()` in `input.cc`;
- calls `top()` in `top.cc`;
- calls `exit_tn(-YES)`, which stops the run through the typed-stop route and returns status zero.

The context, the scope and the guard are destroyed in the reverse order when the run ends, whatever
the exit route. The whole contract is in [embedded_lifecycle](embedded_lifecycle.md) and
[run_context](run_context.md).

## The input

`input()` in `input.cc` reads the input file in two parts.

The initialization part runs until the keyword `end_initia`. Each keyword is read with
`input_read_string()`, and each one sets a switch of `tn::InitState` and reserves its unknowns: the
running offset `unknown_indx` gives the position of the unknowns of the keyword in the nodal vector,
and the offset is stored in the matching `*_indx` member of the state. The `derivatives` keyword sets
`nder` to `1 + ndim + 1`, the number of unknowns per primary unknown.

When the initialization part ends, `db_initialize()` in `database.cc` builds the record schema and the
name lookup index, and the dof names are derived from the unknown layout.

The data part runs until `end_data`. Each line names a record through `db_number()` and writes it
with `db()`; the mesh readers (`input_gmsh_read()`, `input_abaqus_read()`, `input_feflow_read()` in
`input.cc`) plug in when their keyword appears. When the data part ends,
`groundflow_phreatic_only_apply()` filters the phreatic records, `strain_volume_setup()` runs, the
required records are checked with `input_check_required()`, and the parser's temporary state is
released.

## The control loop

`top()` in `top.cc` starts with the run-wide options: the print precision, the number of processors,
the stabilization and the element-loop switches, the initialization of the node dofs, and the copy of
the normal version into the start version.

Then it walks the control indices:

```
for ( icontrol=start_control; icontrol<=max_control; icontrol++ )
```

An index is entered only when it carries a `control_` record or when it is the last one. At the entry
of an index the program stores the index in the `ICONTROL` record, meshes the GiD batch of the index
with `mesh_gid_batch()`, reads the records of the index with `input_control_input()` and applies the
element group with `control_element_group_apply()`.

An index with a `control_timestep` record runs one or more time steps; an index without one runs a
single step without a time increment. The size of the time step, the number of equilibrium
iterations and the automatic step-size rules are read from the `control_timestep*` records.

At the end of an index the program calls `control_system_call()` (the `control_system_call` record),
compresses the output files when `control_zip` asks for it, and lets `inverse_calculation()` in
`inverse.cc` run the sensitivity analysis of the inverse calculation.

## A time step

### Step start

`step_start()` in `top.cc` opens the step. It refreshes the mesh scans (`mesh_boundary_set()`,
`node_geometry_present_calculate()`, `element_geometry_present_calculate()` and
`element_print_group_data_values_calculate()`), reads the runtime file with `input_runtime()` and
honours the `exit_tochnog` record.

The one-shot operations of the control index run here, guarded by the flag
`step_start_control_entry`: the tensor macros (`macro()`), the geometry adjustment
(`adjust_geom()`), the mesh copy, move, switch, mirror, rotate, delete, keep, duplicate, removal and
conversion, the interface generation and the remeshing.

`step_start()` is called twice with different tasks: with the task `YES` for a step that follows a
time increment, and with the task `NO` for a control index without a time step.

### The equilibrium loop

The equilibrium loop of `top()` repeats the iteration while the iteration count is below the
minimum, or while the residual ratio is above the criterion, and while the iteration count does not
exceed the maximum. Each iteration does:

1. `iteration_start()` in `top.cc` refreshes the per-iteration state.
2. `bounda()` in `bounda.cc` applies the prescribed degrees of freedom and the boundary loads, and
   the snapshot of the right-hand side is taken.
3. `unknown_freeze()` in `unknown.cc` freezes the unknowns of the iteration.
4. When `options_elementloop` is `-YES`, `element_loop()` in `elem.cc` assembles the elements and the
   edges. With `options_nonlocal_softvar` active, `top()` first runs an additional element loop for
   the local pass and `calc_nonlocal_softvar()`, then runs the ordinary assembly loop.
5. `parallel_contact()` in `contact.cc` computes the contact forces; it is called directly and runs
   serially, because a contact element reads the right-hand side of the other contact elements.
6. `force_point_calculate()` in `force.cc` applies the point forces when the velocity dofs exist.
7. `parallel_new_dof_before()` in `dof.cc` assembles the nodal terms that do not depend on the
   material.
8. `slide()` in `slide.cc` applies the sliding friction.
9. `solve()` in `so.cc` solves the system and writes the solution into the nodal unknowns.
10. `parallel_new_dof_diagonal()` in `dof.cc` updates the non-principal nodal unknowns.
11. `mpc_node_apply()` in `mpc.cc` re-synchronises the slaves of the multi-point constraints with
    the solved masters.
12. `locate()` in `locate.cc` locates the nodes in the mesh, and
    `post_node_rhside_fixed_free()` in `post.cc` computes the reported residual.

The iteration count and the residual ratio of the last iteration drive the automatic time-stepping
rules of `control_timestep_iterations_automatic` and
`control_timestep_iterations_automatic_stop`.

### The element loop

`element_loop()` in `elem.cc` prepares the assembly: it clears the support forces, the inertia sums
and the per-thread workspaces, and it freezes the group data with `get_group_data_freeze()`. It then
dispatches `parallel_element_loop()` in the worker pool and merges the per-thread nodal buffers in
thread order.

`parallel_element_loop()` walks the element list and calls `elem()` in `elem.cc` for each element.
`elem()` evaluates the element: the shape functions and the integration points come from `pol()` in
`polynom.cc`, the material from `materi()` in `materi.cc`, the elastic matrix from `C_matrix()` in
`elasti.cc` and the yield and flow rules from `plasti_rule()` in `plasti.cc`; the structural
elements have their own routines (`truss()` in `truss.cc`, `beam_3d()` in `beam.cc`, `spring()` in
`spring.cc`, `contactspring()` in `conspr.cc`, `interface_element()` in `interface.cc`), and the edge
contributions come from `area()` in `area.cc`.

### The solve

`solve()` in `so.cc` numbers the solver degrees of freedom, assembles the system and hands it to a
backend of `so_linear.cc`; the iterative backend is `solve_iterative_bicg()` in `so_bicg.cc`. The
fallback chain between the backends, the memory guard and the band retry are in `so.cc`. The
interface of the backends is in [linear_solver_interface](linear_solver_interface.md).

### The passes after the solve

After the equilibrium loop, `top()` runs the post-solve material state pass: a full element loop on
the final iterate, without storing a matrix, so the integration-point state and the non-principal
nodal unknowns no longer lag the solved velocity. When that pass does not apply, the hoisted
stress-only sync refreshes the stress slots instead. Both are described in
[post_solve_material_state_pass](post_solve_material_state_pass.md) and
[nodal_stress_post_solve_sync](nodal_stress_post_solve_sync.md).

Then the converged version becomes the normal version:

```
db_version_copy( VERSION_NEW, VERSION_NORMAL );
db_version_delete( VERSION_NEW );
```

and `element_dof_nodal_set()` in `miscel.cc` writes the per-element nodal values of the converged
state, and `post_element_force_calculate()` in `calcul_force.cc` the cross-section forces.

### Step close

`step_close()` in `top.cc` closes the step: it counts the steps and the time steps, applies the
markers of the initial degrees of freedom and prints the results of the step (the database, the GiD
output, the history files and the other control prints). For a converged timestep, `top()` calls
`control_system_call()` immediately before `step_close(YES, ...)`: that is the end-of-timestep
invocation. A control index without timesteps calls `step_close(NO, ...)` and then reaches the common
end-of-control-index invocation described above; `step_close()` itself never calls
`control_system_call()`.

A control index may repeat itself: `repeat()` in `repeat.cc` returns true when the
`control_repeat` record asks for another pass over the same index.

## The end of the run

`exit_tn()` in `miscel.cc` is the normal end of a calculation. It reports the non-converged
plasticity, evaluates the stale post records once more, writes the final `.dbs` database and the
final GiD output, and checks the target records against their tolerance. A failed target check ends
the run with a nonzero status, but it is not an error stop: no error files are written.

`exit_tn()` reaches the boundary of `tn::run_main()` through the typed-stop route, so the context is
destroyed in the documented order and the status of the run becomes the status of the process. The
error routes, the partial output files and the one-shot error handlers are in
[error_path](error_path.md).

## Where each module plugs in

| Point of the run | Function | Module |
|---|---|---|
| Process entry | `main()` | `tn.cc` |
| Run boundary and context | `tn::run_main()`, `run_once()` | `tn_run.cc` |
| Context installation | `tn::RunScope`, `tn::RunGuard` | `run_context.h`, `run_context.cc` |
| Per-run initialization | `initialize()` | `initia.cc` |
| Input file | `input()`, `input_read_string()` | `input.cc` |
| Record schema and storage | `db_initialize()`, `db()`, `db_number()` | `database.cc`, `db_records.cc` |
| Control loop | `top()` | `top.cc` |
| Step start | `step_start()` | `top.cc` |
| Iteration start | `iteration_start()` | `top.cc` |
| Prescribed dofs and boundary loads | `bounda()` | `bounda.cc` |
| Freeze of the unknowns | `unknown_freeze()` | `unknown.cc` |
| Element assembly | `element_loop()`, `parallel_element_loop()`, `elem()` | `elem.cc` |
| Shape functions and integration points | `pol()` | `polynom.cc` |
| Material and stress | `materi()`, `set_stress()` | `materi.cc`, `stress.cc` |
| Yield and flow rules | `plasti_rule()` | `plasti.cc` |
| Edge integration | `area()` | `area.cc` |
| Contact | `parallel_contact()` | `contact.cc` |
| Point forces | `force_point_calculate()` | `force.cc` |
| Sliding friction | `slide()` | `slide.cc` |
| Linear solve | `solve()` | `so.cc`, `so_linear.cc`, `so_bicg.cc` |
| Multi-point constraints | `mpc_node_apply()` | `mpc.cc` |
| Nodal terms before the solve | `parallel_new_dof_before()` | `dof.cc` |
| Nodal unknowns after the solve | `parallel_new_dof_diagonal()` | `dof.cc` |
| Results of the step | `step_close()` | `top.cc` |
| End of the run | `exit_tn()` | `miscel.cc` |

## History

This page was written for the developer manual of the GNU port, to replace the absence of a page
that described the run from end to end.
