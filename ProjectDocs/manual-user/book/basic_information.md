# Basic information

Tochnog GNU reads a text model, advances its physical fields through a sequence of control indices, and writes the resulting database and selected post-processing files.

## Running a calculation

Save the model as a `.dat` file and pass it to the executable:

```
tochnog model.dat
```

With no argument, `run_once()` in `tn_run.cc` reads `tn.dat`. With one argument, it reads that file. If the argument has no dot, `run_once()` appends `.dat`; therefore `tochnog model` also reads `model.dat`. More than one argument produces the usage message and an error exit.

For `model.dat`, the output base name is `model`. More generally, `run_once()` takes the part of the argument before its first dot as the base name. Run the program in the directory that contains the model, or give a path to it. Relative names used by `include` and mesh-import records are resolved by the process working directory, not by a project file.

Console output reports the progress of the calculation. It can be redirected without changing the model:

```
tochnog model.dat > model.out
```

A successful calculation returns status 0. Input and calculation errors pass through `tn::fatal()` and return a nonzero status. The start, ready and error messages are also appended to `tn.log` by `input()` in `input.cc` and the exit routines in `miscel.cc`.

![From an input model to databases and post-processing files](fig/basic_workflow.svg)

## Analysis capabilities

The initialization records select the physical fields. The data records then supply the mesh, groups, material laws, boundary conditions, loads, controls and output requests. The main analysis families are:

| Analysis family | Principal input and implementation | Typical uses |
|---|---|---|
| Mechanical deformation | `materi_velocity` activates the primary velocity field; `materi.cc`, `stress.cc` and `calcul_force.cc` evaluate material response and nodal forces. | Elasticity, plasticity, hypoplasticity, damage, viscoelasticity, thermal strain, static and dynamic solid mechanics. |
| Heat conduction and convection | `condif_temperature` activates temperature; `condif.cc` evaluates the thermal terms. | Conduction, prescribed temperature, heat sources, convection and radiation boundaries, thermal coupling. |
| Groundwater flow | `groundflow_pressure` activates pressure; `groundfl.cc` evaluates flow and storage. | Saturated and unsaturated flow, seepage, phreatic conditions and consolidation with mechanical deformation. |
| Scalar wave propagation | `wave_fscalar` and `wave_scalar` activate the wave fields; `wave.cc` evaluates the wave terms. | Transient scalar-wave problems. |
| Electromagnetic field storage | `maxwell_fe`, `maxwell_e`, `maxwell_er` and `maxwell_ei` select Maxwell fields in `input.cc`, but `maxwell()` in `maxwell.cc` currently stops with “maxwell is not available.” | Input/storage names are present; a Maxwell calculation is not currently available. |
| Contact and interfaces | `interface.cc` and `contact.cc` evaluate interface elements, contact springs, gap states and friction. | Joints, contact constraints, frictional sliding and frictional heat generation. |

The [Input file](../input_file.md) chapter lists every initialization record and its dependencies. The constitutive models and field equations are developed in the theory chapters; the [keyword reference](../README.md) gives the exact syntax of each data record.

## Element and mesh families

`node` records define coordinates and `element` records connect nodes. `polynom.cc` supplies interpolation polynomials and `pol()` evaluates their local values and derivatives. The implemented families include:

- one-dimensional bars;
- two-dimensional triangles and quadrilaterals;
- three-dimensional tetrahedra, prisms and hexahedra;
- trusses, beams, springs and membranes, implemented in `truss.cc`, `beam.cc`, `spring.cc` and `membrane.cc`;
- interface and contact elements, implemented in `interface.cc` and `contact.cc`.

Linear simplex elements and tensor-product element families are available, together with quadratic and higher-order variants where their reference pages say so. Continuum elements use numerical integration at integration points. [Three-dimensional elements](../element_3d.md) gives a runnable solid-element example, and [Conventions](../conventions.md) defines the tensor-product node order.

Mesh records can generate macro meshes, refine or split elements, extrude two-dimensional meshes, generate interfaces, and transform or delete selected regions. These operations act on the same database as the calculation. Mesh import is separate from mesh output: [input_gmsh](../input_gmsh.md), [input_abaqus](../input_abaqus.md) and [input_feflow_mesh](../input_feflow_mesh.md) read their respective external formats.

## Space and time discretization

In space, the domain is divided into elements connected by nodes. `polynom.cc` and the element modules construct interpolation and integration data; `calcul_force.cc` assembles element contributions into nodal forces and matrix terms. Primary unknowns are selected before `end_initia`. Other fields, such as stress or strain, are recovered or calculated from those unknowns and the material laws.

In time, [control_timestep](../control_timestep.md) divides the analysis into discrete steps. Control indices order the steps and associate them with output, mesh operations and other `control_*` records. [inertia_apply](../inertia_apply.md) selects inertia terms, while `materi_dynamic` and the timestep records control the dynamic and incremental calculation. Automatic timestep controls can adjust the step size in response to iteration behavior. A model can therefore represent static, quasi-static or dynamic behavior without changing the input-file structure.

Lagrangian, Eulerian-convection and mixed mesh-motion records operate on the same nodal and element state. Their applicability depends on the active physical fields and element types; use the individual `convection_*`, `mesh_*` and material-memory pages when combining them.

## Pre-processing and post-processing

Tochnog GNU does not require a particular graphical pre-processor. A model can be written directly, generated by a script, imported from a supported mesh format, or built with the GiD batch-meshing records.

| Program or format | Role in Tochnog GNU | Implementation and records |
|---|---|---|
| GiD | Geometry and batch mesh generation; mesh and result visualization. `mesh_gid_*` and [control_mesh_gid_batch](../control_mesh_gid_batch.md) drive pre-processing. | `print_gid()` in `print_gi.cc` selects the writer; `print_gid_6()` in `print_g6.cc` writes `<base>.flavia.msh` and `<base>.flavia.res`. Final GiD output defaults to `-yes`; `print_gid_calculation -no` disables it in `exit_tn()` in `miscel.cc`. |
| Gmsh | Mesh import and Gmsh 2.2 output. | `input_gmsh_read()` in `input.cc` imports a mesh. `print_gmsh()` in `print_gm.cc` implements [control_print_gmsh](../control_print_gmsh.md). |
| VTK | Legacy VTK unstructured-grid files for tools such as ParaView. | `print_vtk()` in `print_vt.cc` implements [control_print_vtk](../control_print_vtk.md) and writes `<base>.vtk` or separate index/sequence files. |
| Tecplot | Mesh and nodal-result plots. | `print_tecplot()` in `print_te.cc` implements [control_print_tecplot](../control_print_tecplot.md) and writes `.plt` files. |
| CalculiX FRD | Mesh and nodal results for CGX, FreeCAD and PreProMax. | `print_frd()` in `print_fr.cc` implements [control_print_frd](../control_print_frd.md) and writes `<base>.frd` or separate files. |
| Plain text and tabular data | Time histories, selected nodal values and programmatic post-processing. | `print_hi.cc` writes `.his`; `print_tb.cc` implements [control_print_tabular](../control_print_tabular.md) for CSV and SQLite. |

End-of-run Gmsh, Tecplot and VTK output is controlled by `print_gmsh_calculation`, `print_tecplot_calculation` and `print_vtk_calculation`. `exit_tn()` in `miscel.cc` reads each of the three with `print_option()` and a default of `-no`; their `control_print_*` counterparts can still write selected states during the run.

## Files used by Tochnog

The following table separates model inputs from results and internal files. Names in angle brackets describe a pattern; do not type the angle brackets literally.

| File | Purpose and producer |
|---|---|
| `<base>.dat` | Main initialization and data input, read by `input()` in `input.cc`. |
| Included files and imported meshes | Additional input read by `input_read_string()` or the `input_*` mesh readers. |
| `<base>.run` | Optional runtime input, read by `input_runtime()` in `input.cc`. Runtime input uses the restricted simple-record reader, not the full define/arithmetic/range parser. |
| `<base>.dbs` | Final text database containing model and calculated state. `print_database()` in `print_db.cc` writes it by default; [print_database_calculation](../print_database_calculation.md) controls this output. |
| `<base>_<index>.dbs` or `<base>_<counter>.dbs` | Database snapshots selected by [control_print_database](../control_print_database.md) and written by `print_db.cc`. |
| `tn.log` | Accumulated start, ready, warning and error messages. Unlike the base-named outputs, this name is fixed. |
| `<base>.flavia.msh`, `<base>.flavia.res` | GiD mesh and results from `print_gid_6()` in `print_g6.cc`. |
| `<base>.msh`, `<base>.vtk`, `<base>.plt`, `<base>.frd` | Gmsh, VTK, Tecplot and CalculiX results from their respective print modules. |
| `.his`, `.csv`, `.sqlite` | Selected histories and tabular results from `print_hi.cc` and `print_tb.cc`. |
| `tn.dvd` | Data-versus-data output from `print_da.cc`; `run_once()` truncates it at the start of each run. |
| `tn.tmp` | Internal scratch/output name used by database and GiD printing paths. Do not rely on it as a model input name. |

A `.dbs` file is text and uses input-like records, but it is a calculated database rather than the original model. Keep the original `.dat` file and any included or imported files as the reproducible source of the analysis.

## Next step

Read [Input file](../input_file.md) for the complete input structure and runnable mechanism examples, then work through the [elastic-block tutorial](../tutorial_elastic_block.md).

## Sources

- Dennis Roddeman, *TOCHNOG User's Manual*, chapter 2, “Basic information,” especially “How to perform a calculation and how to get started,” “Plotting programs,” “Space discretization, time discretization,” “Program capabilities,” and “Files used by Tochnog.” GNU GPL. [Manual contents](https://tochnog.sourceforge.net/tnu/tnu.html).
- Program behavior and current format details were checked against `tn_run.cc` (`tn::run_once()`), `input.cc` (`input()`, `input_read_string()` and `input_runtime()`), `miscel.cc` (`exit_tn()`), and the element and output modules named above.
