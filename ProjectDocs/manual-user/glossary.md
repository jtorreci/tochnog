# Glossary

Recurring terms used by the Tochnog GNU user manual.

| Term | Meaning |
|---|---|
| **control index** | Integer label shared by a `control_timestep` and the control records that act during its steps. |
| **data part** | Portion after `end_initia` and before `end_data`; it contains the mesh, materials, loads, controls and output selections. |
| **database / `.dbs`** | Tochnog's collection of indexed records and their current values; the final file `<base>.dbs` contains the end-of-run state. |
| **dof** | Degree of freedom: one scalar unknown or derived physical value, such as `-velx` or `-sigxx`. |
| **element** | Finite element defined by an `element` record, its type and its ordered node connectivity. |
| **element group** | Integer group label assigned to elements; `group_type` and other `group_*` records give the group its physical properties. |
| **geometry entity** | Indexed point, line, surface, volume or set used to select nodes or regions without listing every node. |
| **GiD / Flavia** | Post-processing output family using `.flavia.msh` for the mesh and `.flavia.res` for results. |
| **Gmsh** | Mesh and post-processing format; imports use `input_gmsh`, and `control_print_gmsh` writes Gmsh 2.2 `.msh` files. |
| **groundflow** | Groundwater-flow field and its associated pressure, permeability and storage records. |
| **group** | Named by an integer index, a collection of element properties or elements sharing those properties. |
| **history file** | A `.his` file containing time and a selected record value at successive output steps. |
| **index** | Integer identifying one instance of a record, node, element, group, boundary or control sequence. |
| **initialization part / initia** | Portion before `end_initia`; it selects active fields and run-wide settings. “Initia” also appears in record and source terminology. |
| **integration point** | Location inside an element where strains, stresses and other constitutive quantities are evaluated. |
| **material group** | Element group whose `group_type` includes `-materi`; its `group_materi_*` records define constitutive properties. |
| **MPC** | Multi-point constraint: a linear relation among degrees of freedom at one or more nodes. |
| **no_index** | Record-table property meaning that the input record has no leading index argument; it is not an input keyword. |
| **node** | Numbered point with coordinates and active nodal degrees of freedom. |
| **node_dof** | Indexed record storing the active dof values at one node; target and output records select a component by its label. |
| **node_dof_calcul** | Record containing calculated or post-processed nodal values rather than the primary `node_dof` state. |
| **phreatic level** | Water level used to determine static pore pressure and saturated or unsaturated regions. |
| **post point** | Arbitrary spatial point at which `post_point` interpolates element values into `post_point_dof`. |
| **primary dof** | Degree of freedom solved or prescribed directly, as opposed to a derived output quantity. |
| **range** | Node or index selection enclosed by `-ra ... -ra`, containing explicit values or `-from`, `-to` and optional `-step`. |
| **record** | Keyword and its associated index and values in an input or database. |
| **target** | `target_item` and `target_value` pair that checks a calculated value within a tolerance at the end of a run. |
| **timestep** | One advance of simulation time; `control_timestep` specifies its size and the interval covered by a control index. |
| **total pressure** | Pore pressure in the mechanical effective-stress split, distinct from the groundflow `-pres` head when gravity and elevation contribute. |
| **VTK** | Visualization Toolkit unstructured-grid output written as `.vtk`, commonly opened with ParaView. |

For input syntax and sign conventions, see [Input file](input_file.md) and
[Conventions](conventions.md).
