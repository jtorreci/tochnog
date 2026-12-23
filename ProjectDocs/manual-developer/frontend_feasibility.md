# Front-end feasibility study

**Status:** design study for milestone M20; no front-end code is implemented.
**Scope:** compare an ElmerStudio integration, other open pre/post-processors, and an own Tochnog front end that reuses existing components. The owner direction is recorded in `odd/tasks/user-manual.md` L40, L42 and L43: study ElmerStudio and prefer an own front end that inherits useful parts if that reduces effort.

## 1. Required Tochnog workflow

A useful first front end must cover this path without hiding the text input:

1. create or import geometry and a mesh;
2. assign Tochnog groups, materials, boundary conditions and control records;
3. generate a valid `.dat` input and keep an advanced-text editing route;
4. start and stop the solver, show diagnostics and preserve the exit status;
5. display nodal and element results over control indices and time;
6. save a project that can reproduce the generated input and results.

Tochnog already has useful interchange points. `input_gmsh` reads Gmsh 2.2 ASCII meshes, while `control_print_vtk`, `control_print_gmsh` and `control_print_frd` write result formats consumed by common visualization tools ([input_gmsh](input_gmsh.md), [control_print_vtk](control_print_vtk.md), [control_print_gmsh](control_print_gmsh.md), [control_print_frd](control_print_frd.md)). `control_print_tabular` also provides CSV and, when enabled, SQLite output for plots and queries ([control_print_tabular](control_print_tabular.md)).

These are interchange formats, not a complete GUI model. In particular, the current Gmsh input reader supports a limited set of 2D elements and does not build Tochnog groups from physical-group tags; a front end must either write group records explicitly or extend that importer in a separate, tested work unit ([input_gmsh](input_gmsh.md)).

## 2. ElmerStudio

### Architecture and reuse opportunities

[ElmerStudio](https://altelmer.github.io/ElmerStudio/) is a desktop model builder for Elmer FEM. Its [source repository](https://github.com/AltElmer/ElmerStudio) describes a Model Builder tree, settings panels, a ribbon, geometry selection, materials, studies and results. Its [requirements](https://github.com/AltElmer/ElmerStudio/blob/main/requirements.txt) identify a Python stack based on PySide6, VTK, PyVista, PyVistaQt, Gmsh, NumPy and Matplotlib.

The documented [programming interface](https://altelmer.github.io/ElmerStudio/reference/programming.html) separates model construction, geometry, meshing, solver-input generation, study execution and result reading. `StudyRunner` runs a study and returns solution folders; `Solution` exposes fields, derived values, probes and PyVista grids. The same documentation says that the API is not frozen. This is useful reuse potential, but not a stable compatibility contract.

Solver selection is currently a fixed list in [`elmerstudio/core/backends/__init__.py`](https://github.com/AltElmer/ElmerStudio/blob/main/elmerstudio/core/backends/__init__.py): Elmer, OpenFOAM, NASTRAN-95 and OpenCourant. Adding `tochnog` to that list is only the dispatch point. A real adapter also needs Tochnog-specific model schema, input generation, process control, diagnostics and result naming. ElmerStudio's public API reduces the cost of calling its internals from a fork or a derived application; it does not amount to a third-party plug-in API.

### Licence

The [ElmerStudio licence](https://github.com/AltElmer/ElmerStudio/blob/main/LICENSE) is GPL version 2, with the standard "or (at your option) any later version" notice. Tochnog can therefore reuse its code in a GPL-compatible derivative, subject to preserving copyright, licence and source obligations. This is licence compatibility, not evidence that the internal architecture is stable.

### Fit

Reusable with the highest expected value:

- Qt model-tree and ribbon interaction patterns;
- Gmsh/OpenCASCADE geometry and meshing integration;
- VTK/PyVista rendering, selection, probes and plots;
- study execution, parameter-sweep and headless-run ideas;
- project serialization patterns and automated GUI/tutorial tests.

Parts that should not be reused unchanged:

- Elmer's physics and material schema as the Tochnog data model;
- Elmer SIF generation and Elmer-specific solver discovery;
- result aliases and units that assume Elmer variable names;
- the fixed backend registry as if it were a supported external plug-in mechanism.

## 3. Comparison of open front ends

Effort below is a planning estimate for a small but usable Tochnog vertical slice: import/create a mesh, edit a limited geotechnical model, generate `.dat`, run Tochnog and plot displacement, pressure and stress. It is not an upstream estimate.

| Option | Licence and stack | What can be reused | Main cost or mismatch | Relative effort |
|---|---|---|---|---|
| **ElmerStudio fork with a Tochnog backend** | [GPL-2.0-or-later](https://github.com/AltElmer/ElmerStudio/blob/main/LICENSE); [Python, PySide6, VTK/PyVista, Gmsh](https://github.com/AltElmer/ElmerStudio/blob/main/requirements.txt) | Geometry, meshing, desktop UI, solver execution and result viewers; the public scripting layer is documented in [Programming ElmerStudio](https://altelmer.github.io/ElmerStudio/reference/programming.html) | No documented external plug-in API; the [backend list is fixed](https://github.com/AltElmer/ElmerStudio/blob/main/elmerstudio/core/backends/__init__.py), and the model is organized around Elmer physics. A fork needs continuing upstream merges | **Medium initially, medium-high for broad geotechnical coverage** |
| **FreeCAD FEM workbench extension** | [LGPL-2.1-or-later](https://github.com/FreeCAD/FreeCAD/blob/main/LICENSE); [C++, Python, Qt and OpenCASCADE](https://github.com/FreeCAD/FreeCAD#underlying-technology) | Mature parametric CAD, document model, Python API, meshing and post-processing; the [FEM Workbench](https://wiki.freecad.org/FEM_Workbench) already integrates Gmsh/Netgen and several solver controllers | A Tochnog solver object, writer and result reader are feasible, but Tochnog's keyword and group semantics must be mapped into FreeCAD document objects. The full CAD/FEM application is much broader than the required front end | **Medium-high** |
| **PrePoMax fork or solver addition** | [GPL-3.0-or-later](https://github.com/PrePoMax/PrePoMax/blob/master/LICENSE); [.NET Windows and native VTK](https://github.com/PrePoMax/PrePoMax#prerequisites) | Mature mesh/results UI and separation between model, meshing, solver and visualization; Gmsh, Netgen and Mmg are packaged as meshers | Strong CalculiX orientation and a Windows/.NET implementation make direct reuse by Tochnog's likely Python front end expensive. GPL-3.0-or-later distribution also needs a deliberate licence decision | **High** |
| **SALOME module or plug-in** | [LGPL-2.1 for the platform](https://www.salome-platform.org/?page_id=2630), with separately licensed prerequisites; C++/Python and CORBA | Modular [geometry, mesh, MED and ParaVis components](https://docs.salome-platform.org/latest/tui/GUI/salome_architecture_page.html), plus Python scripting and solver-component integration | CORBA/KERNEL/GUI integration and MED-centric data exchange are substantial infrastructure for a first Tochnog GUI. Some optional binary meshing components have separate commercial terms, listed on the [licence page](https://www.salome-platform.org/?page_id=2630) | **High** |
| **Own Tochnog front end, reusing focused libraries and selected ElmerStudio code** | Tochnog-owned GPL application; candidate stack matches ElmerStudio's [Python/PySide6/VTK/Gmsh dependencies](https://github.com/AltElmer/ElmerStudio/blob/main/requirements.txt) | Keep the Tochnog data model and input semantics; reuse geometry, meshing and visualization components without inheriting an Elmer-shaped project model | Requires owning the application shell, project format, validation and release packaging. The scope must stay narrow to avoid building another general CAD system | **Medium for a vertical slice; lowest long-term mismatch** |

## 4. Plug-in versus own application

### Tochnog inside ElmerStudio

A prototype could add a backend in a fork and call the existing geometry, meshing and VTK layers. This is the fastest way to test whether ElmerStudio's interaction model suits Tochnog. It is not a low-risk final architecture until the backend boundary is made explicit and supported: the current fixed registry and unfrozen Python API mean that an external package would depend on implementation details.

The decisive test is not whether a `tochnog` enum can be added. It is whether a single model can represent Tochnog records such as `group_materi_*`, `bounda_*`, `control_timestep`, staged construction, ground flow and post-processing without parallel shadow state. If those require an ElmerStudio-specific model plus a separate Tochnog model, the fork has become two applications joined by conversion code.

### Own front end with reused parts

An own application can use the same open libraries while making the Tochnog record model authoritative. The proposed boundaries are:

- **Project model:** typed Tochnog records and groups, with an escape hatch for raw keywords not yet represented by forms.
- **Geometry/mesh adapter:** Gmsh for CAD kernels and mesh generation; explicit mapping from Gmsh physical groups to Tochnog groups.
- **Solver adapter:** initially a subprocess that writes `.dat`, runs the selected binary with resource limits and captures stdout/stderr and the exit code. This follows the subprocess alternative in `ProjectDocs/MODERNIZATION-MILESTONES.md` M14 and does not require the later in-process port.
- **Results adapter:** read VTK first through PyVista; add Gmsh/FRD only when a required field or element cannot be represented correctly. Use tabular output for plots rather than reconstructing time histories from screenshots or text.
- **UI:** PySide6 model tree, property editor, VTK view and run panel. Keep generated input visible and diffable.
- **Validation:** golden `.dat` generation tests, round-trip project tests and result-reader tests against existing suite outputs.

An in-process Python binding can replace the subprocess adapter later, after the error path, run context and output sink milestones make repeated embedded runs safe. The GUI should not wait for that port.

## 5. Recommended delivery path

**Recommendation: build an own Tochnog front end, using PySide6, Gmsh and VTK/PyVista, and reuse selected GPL-compatible ElmerStudio modules where their actual interfaces fit. Do not commit to an ElmerStudio plug-in as the final architecture.**

Use a short, disposable ElmerStudio-fork prototype only to answer the remaining integration questions and to measure reuse. Do not translate Tochnog into Elmer's physics schema merely to preserve the fork.

Suggested stages:

1. **Spike:** one existing 2D geotechnical input; import its Gmsh mesh, generate the same `.dat`, run Tochnog as a subprocess and display displacement and pressure from VTK. Record which ElmerStudio modules were reusable without modification.
2. **Vertical slice:** project save/load, materials and boundary forms for that model family, raw-keyword fallback, diagnostics and cancellation. Establish golden-input and result-reading tests.
3. **Generalization:** staged control indices, ground flow, stresses and integration-point results; decide from measured conversion cost whether any ElmerStudio fork code remains worthwhile.
4. **Packaging and broader physics:** only after the vertical slice is reproducible on the supported platforms.

### Decisions and proof still needed

- Choose the initial physics/model family and the exact VTK fields required for it.
- Verify Gmsh physical-group to Tochnog group mapping, including the supported element set.
- Confirm that the chosen VTK output contains every required per-step nodal and element quantity; add a separate Tochnog writer task only if it does not.
- Prototype reuse of ElmerStudio geometry, study and results modules and record upstream revision, modifications and licence notices.
- Estimate release effort after the spike; the comparison above is not a schedule commitment.
- Keep raw `.dat` editing and command-line execution as supported paths, so the GUI never becomes the only way to reproduce a run.
