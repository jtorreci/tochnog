# architecture — developer

**Status:** complete

This page is the entry point of the developer manual. It says where the code lives, which
structures hold the state of a calculation, and which page to read next for each topic. It describes
the current state of the C++ port only; the pages it links to describe the details.

## The source layout

The program is a flat set of translation units at the root of the repository: 131 `.cc` files and 24
`.h` files. There is no `src/` directory. The makefile uses an explicit object list rather than
compiling every root `.cc`: `print.cc`, `print_cm.cc` and `print_gd.cc` are present in the source
layout but are not in the `tochnog` target's object list. The table below groups every root `.cc` file by
what it holds, including those three unlinked translation units; each appears in exactly one row.

| Area | Files | What it holds |
|---|---|---|
| Entry point and run lifecycle | `tn.cc`, `tn_run.cc`, `run_context.cc`, `initia.cc`, `error.cc`, `time.cc`, `date.cc`, `sysposix.cc`, `sysother.cc`, `syssgi.cc` | `main()`, `tn::run_main()`, the run context and its scope, the initialization of a run, the fatal-error machinery, the CPU clock, and the three interchangeable thread-pool backends: the makefile compiles exactly one of them, selected by `SYS_FILE` (`sysposix.cc` is the canonical one and the one the build script asks for, `sysother.cc` is the serial fallback and `syssgi.cc` the fork-based one). |
| Input and parser | `input.cc`, `range.cc`, `data.cc`, `macro.cc` | The input file: the initialization part, the data part, the runtime file, the value ranges, the `define`/`mrange`/`mstring` machinery, the data-item arithmetic and the tensor macros. |
| Database and records | `database.cc`, `db_records.cc` | The record storage engine and its free API (`db()`, `db_get()`, `db_put()`, `db_number()`, `db_allocate()`), the record schema (`kRecordNames`, `db_records_initialize()`), the versions, the name lookup index and the calculated names. |
| Control loop | `top.cc` | `top()`, the control-index loop, `step_start()`, `iteration_start()`, `step_close()`, the equilibrium loop, the automatic time stepping and the per-control hooks. |
| Element loop and constitutive models | `elem.cc`, `dof.cc`, `general.cc`, `materi.cc`, `stress.cc`, `elasti.cc`, `plasti.cc`, `plasti_i.cc`, `hyperela.cc`, `viscoela.cc`, `visconon.cc`, `viscosit.cc`, `maxwell.cc`, `damage.cc`, `failure.cc`, `membrane.cc`, `hypoplas.cc`, `user.cc`, `derived.cc`, `mat_diff.cc`, `nonloc.cc`, `volume.cc`, `wave.cc`, `incremental.cc` | The assembly of an element, the nodal unknown update after the solve, the density, the stress update, the yield and flow rules of every plasticity model, the elasticity laws, the viscoelasticity, the damage, the nonlocal softening and the incremental driver. |
| Shape functions, quadrature and geometry | `polynom.cc`, `integra.cc`, `point_el.cc`, `project.cc`, `intersec.cc`, `geometry.cc`, `geometry_moving.cc`, `filter.cc`, `area.cc` | The integration rules and the stress recovery (`pol()`), the Gauss and Lobatto rules, the point location inside an element, the geometric predicates, the geometry entities and the edge integration (`area()`). |
| Mesh and topology | `mesh.cc`, `mesh_gid.cc`, `mesh_map.cc`, `mesh_remove.cc`, `map.cc`, `new_mesh.cc`, `create.cc`, `delete.cc`, `node.cc`, `group.cc`, `generate.cc`, `extrude.cc`, `split.cc`, `refine_g.cc`, `refine_l.cc`, `remesh.cc`, `renumber.cc`, `adjust.cc`, `change.cc`, `merge.cc`, `order.cc`, `locate.cc` | The mesh operations: creation, deletion, copying, extrusion, splitting, refinement, remeshing, renumbering, the GiD mesh batches, the element groups, the generated elements, the node location and the mapping of points between two meshes. |
| Boundary conditions, loads and structural elements | `bounda.cc`, `force.cc`, `slide.cc`, `contact.cc`, `conspr.cc`, `spring.cc`, `truss.cc`, `beam.cc`, `interface.cc`, `tendon.cc`, `crack.cc`, `condif.cc`, `groundfl.cc`, `groundda.cc` | The prescribed degrees of freedom and the boundary loads, the point and edge forces, the gravity, the sliding friction, the contact, the truss, beam, spring, interface and tendon elements, the cracks, the heat conduction and the groundwater flow. |
| Solvers and constraints | `so.cc`, `so_bicg.cc`, `so_linear.cc`, `mpc.cc` | The direct and iterative linear solvers and their fallback chain, the assembly of the operator, the multi-point constraints and the tie generation. |
| Post-processing and output | `post.cc`, `calcul.cc`, `calcul_force.cc`, `pri.cc`, `sqlite.cc`, `tn_output.cc`, `print.cc`, `print_beam_force_moment.cc`, `print_cm.cc`, `print_da.cc`, `print_db.cc`, `print_dl.cc`, `print_dx.cc`, `print_el.cc`, `print_fr.cc`, `print_g5.cc`, `print_g6.cc`, `print_gd.cc`, `print_gi.cc`, `print_gm.cc`, `print_hi.cc`, `print_interface_stress.cc`, `print_ma.cc`, `print_materi_stress_force.cc`, `print_node.cc`, `print_pl.cc`, `print_rs.cc`, `print_tb.cc`, `print_te.cc`, `print_un.cc`, `print_vt.cc` | The console sink, the `post_calcul` operator engine, the post-processing and the printed files: the `.dbs` database, the GiD `.flavia` output, Gmsh, CalculiX, Tecplot, VTK, the history files, the tabular and SQLite export. |
| Checks, diagnostics and utilities | `check.cc`, `miscel.cc`, `math.cc`, `inverse.cc`, `distri.cc`, `repeat.cc`, `restart.cc`, `rotate3d.cc`, `safety_slip.cc`, `unknown.cc` | The input and result checks, the shared utilities (the recovery weights, the environment, the exit handling), the small linear algebra and the random generator, the inverse calculation, the random field distribution, the control repeat and restart, the two-to-three-dimensional continuation, the safety slip surfaces and the freeze and restore of the unknowns. |

The headers follow the same grouping. `tochnog.h` holds the record enum, the numeric constants and
the global declarations of the legacy API. `matrix.h` declares the internal `Matrix` utility;
`tnpetsc.h` is the PETSc interface header; `tnhypo.h`, `tnlapack.h`, `tnsuplu.h` and `tn_sqlite.h`
select their respective optional or external facilities. `tn_error.h`, `tn_format.h`, `tn_output.h`,
`tn_run.h` and `tn_time.h` are the port's own infrastructure. `db_records.h`, `so_linear.h` and
`sqlite.h` declare the record schema interface, the direct solver backends and the optional tabular
store. `task.h` is the Mach task interface of the original program and is used only by the legacy
`syssgi.cc` backend. The state headers `run_context.h`, `db_storage.h`, `input_state.h`,
`init_state.h`, `serial_state.h`, `print_state.h`, `solver_state.h` and `worker_state.h` declare the
run-owned state.

## The run context

A calculation owns its state in `tn::RunContext`, declared in `run_context.h`. The struct is a plain
aggregate of seven members, one per state family:

| Member | Header | What it holds |
|---|---|---|
| `database` | `db_storage.h` | The record values of the run: the dense storage per record and version, the long records, the read flags and the run-defined calculated names. See [database_storage](database_storage.md). |
| `input` | `input_state.h` | The parser state: the `define` tables, the arithmetic and conditional buffers, the include stream, the limits of `mrange` and `mstring`. See [input_state](input_state.md). |
| `init` | `init_state.h` | The switches of the initialization part, the derived unknown layout (`nuknwn`, `npuknwn`, `nder`) and the offsets of the material and field unknowns, the user options and the diagnostic results. See [init_state](init_state.md). |
| `serial` | `serial_state.h` | The serial control flags, the run-owned random generator sequence and the assembly workspaces, one sub-struct per source file. See [serial_state](serial_state.md). |
| `print` | `print_state.h` | The print counters, the sequence numbers of the files, the smoothing windows and the GiD print options. See [print_state](print_state.md). |
| `solver` | `solver_state.h` | The solver workspaces and caches: the direct solver, the iterative operator, the external solver handles, the multi-point constraint ties, the mesh map cache, the rotation state and the safety slip surfaces. See [solver_state](solver_state.md). |
| `worker` | `worker_state.h` | The thread pool of the run, the shared data mutex and the stress-recovery state that the workers read. See [worker_state](worker_state.md). |

The context is installed on a thread by `tn::RunScope` and read through `tn::current_run()` and
`tn::current_database()`. The pointer lives in a thread-local variable, so a worker thread sees the
context of the run that dispatched it. `tn::RunGuard` rejects a second top-level run in the same
process. The whole lifecycle, including the destruction order and the embedded entry point, is in
[run_context](run_context.md) and [embedded_lifecycle](embedded_lifecycle.md).

Two things deliberately stay outside the context: the immutable tables (the record names of
`db_records.cc`, the element shapes, the plasticity constants) and the process resources (the
working directory, the standard streams, the environment and the optional MPI and PETSc runtimes).

## The record schema

Every keyword of the input file is a record. The record number is the position of its name in the
schema of `db_records.cc`; the metadata of each record (its value type, its length, its data class,
whether it carries an index) is set in `db_records_initialize()`. The storage behind the records
lives in `database.cc` and is owned by the `database` member of the context. The model is described
in [database_model](database_model.md); the procedure to add a record is in
[adding_a_feature](adding_a_feature.md).

## Where to read next

- [control_flow](control_flow.md) — the run from `main()` to the end of the calculation, function by
  function.
- [database_model](database_model.md) — `db()` and its tasks, the record schema, the versions and the
  unknown layout.
- [threading](threading.md) — the rules for code that runs in the worker pool.
- [build_and_test](build_and_test.md) — the build, the unit tests, the validation suite, the output
  baseline and the factory gate.
- [adding_a_feature](adding_a_feature.md) — the end-to-end walk-through of a new keyword.
- [run_context](run_context.md) — the run context, the serialized entry and the worker propagation.
- [record_table](record_table.md) — the record schema, its metadata and the procedure to extend it.
- [db_buffer_contract](db_buffer_contract.md) — how to size the buffers given to the database, and the
  audit that checks it.
- [embedded_lifecycle](embedded_lifecycle.md) — the entry point, the exit routes and the teardown
  order of a run.
- [error_path](error_path.md) — the fatal errors, the exception mode and the worker failure.
- [worker_state](worker_state.md) — the thread pool, the per-thread caches and the run generation.
- [output_sink](output_sink.md) — the console sink and how an embedding host redirects it.
- [linear_solver_interface](linear_solver_interface.md) — the direct solver backends and the fallback
  chain.

## History

This page was written for the developer manual of the GNU port, to replace the absence of a
start-here page.
