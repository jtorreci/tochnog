# control_print_gmsh

## Description

`control_print_gmsh` writes the mesh and the nodal/element results in the
**Gmsh 2.2** ASCII format (`.msh` file). The `.msh` files can be opened by
Gmsh, FEniCS, Salome, meshio-based tools and other programs that read the
Gmsh format.

This is the Gmsh counterpart of `control_print_gid` / `control_print_vtk`:
use it when the results are to be viewed or post-processed in Gmsh.

Since BACKLOG C27 (owner decision 2026-11-25) the file follows the layout
of the Tochnog Professional 02-08-2026 byte by byte, except for the
Professional defects listed below.

## Usage

Place it in the data part, with the same `icontrol` index as the
`control_timestep` record whose results you want to export:

```
control_print_gmsh 20 -yes
```

## Parameters

| Parameter | Meaning |
|-----------|---------|
| `20`      | Index of the control record. Must match an active `control_timestep`. |
| switch    | `-yes`: file `<base>.msh`. The first print of the run creates it (an old file is overwritten) with the mesh and the results; every later print appends a `$Comments` header and its results. `-separate_index`: file `<base>_<icontrol>.msh` (3 digits: `_000`, `_012`, `_1234`), rewritten with mesh and results at every print of that index. `-separate_sequential`: a new file `<base>_0000.msh`, `<base>_0001.msh`, ... per print (one counter for all indices). `-no`: nothing. |

`<base>` is the data file name without `.dat`.

## Options

The global records [print_gmsh_dummy](print_gmsh_dummy.md) and
[print_gmsh_node_type](print_gmsh_node_type.md) give the defaults of the
options below; [print_gmsh_calculation](print_gmsh_calculation.md) appends
the final state to `<base>.msh` at the end of the run (not when the last
`-yes` print already holds that time).

- `control_print_gmsh_dummy index switch` — write a dummy point element
  (Gmsh type 15, physical tag 1234) in every node, needed by Gmsh to plot
  vector fields at nodes. Default `-yes`; use `-no` to suppress.
- `control_print_gmsh_element_data index switch` — `-yes` (default):
  element blocks written as `$ElementData` (one value per element). `-no`:
  written as `$ElementNodeData`: per element the number of written
  element nodes, then the element value repeated for every element node,
  in Gmsh node order.
- `control_print_gmsh_node_type index method` (GNU name
  `control_print_gmsh_node_method`) — coordinates used for the nodes:
  `-node` (default), `-node_start_refined`, `-node_deformed_mesh`
  (deformed coordinates when `materi_displacement` is active).

## Output

Every print starts with

```
$Comments
tochnog gmsh file from calculation <data file>
$EndComments
```

followed, once per file, by the mesh:

- `$MeshFormat` `2.2 0 8`.
- `$Nodes`: one line per node, `id x y z ` with the Tochnog node number as
  id (gaps kept, no renumbering), values in `%.12e`, `0.0` for the
  missing coordinates in 1D / 2D.
- `$Elements`: `id type 2 group group nodes ` with the Tochnog element
  number as id and the element group (0 when absent) as both tags. Element
  types: bar2 / truss / beam / truss_beam (1), bar3 (8), tria3 (2), tria6
  (9), quad4 (3), quad8 (16), quad9 (10), tet4 (4), tet10 (11), prism6
  (6), prism15 (18), prism18 (13), hex8 (5), hex27 (12); other element
  types are not written (the Professional 02-08-2026 writes no quad6,
  quad16 or bar4 either; it does not run a hex18, hex64 or prism12 mesh). Then one
  dummy point per node: id = highest element number + node number.
- `$PhysicalNames`: `g g "group_g"` for every group with a `group_type`
  record.

Then the result blocks, all with the header `"name"`, the time, and the
integer tags `step`, number of components (1, 3 or 9), number of entities.
`step` is the number of previous prints into the same file (0, 1, 2, ...
for `-yes`; 0 for the separate files). In this order:

1. `node_bounda_dof_<dof>` (scalar principal dof) or
   `node_bounda_dof_<dof>_x/_y/_z` (one block per component of a vector
   principal dof, `beam_rotation` always `_x/_y/_z`): 1 where the dof is
   prescribed (`bounda_dof` / `bounda_unknown`), else 0.
2. `node_boundary`: 1 on the mesh boundary (continuum meshes only);
   `node_force_gravity` with `force_gravity`: density times gravity,
   averaged over the elements of the node (3 components).
3. `element_beam_force_y`, `_force_z`, `element_beam_moment_x`, `_y`, `_z`
   (beams: the mean of the end forces / moments along the local axis),
   `element_flux_temperature` (with `condif_temperature`: the conductive
   heat flux, mean over the integration points), `element_group`,
   `element_truss_force`, `element_truss_strain` (trusses: value times the
   truss direction).
4. `node_<dof>` for every dof: scalars 1 component, vectors 3 (0 for z in
   2D), matrices (stresses, strains) the full 3x3 tensor row by row.
5. `node_<principal dof>_rhside`: the nodal right-hand side.
6. `element_<dof>` for the integration-point dofs (stresses, strains,
   kappa, damage, ...): the mean over the integration points.
7. `node_<unknown>_<operator>_<name>` for every `post_calcul` result
   (`-total_pressure` of `groundflow_pressure`:
   `node_groundflow_pressure_total_pressure_to_pres`); a `-privec`
   eigenvector is one 3-component block
   `node_<unknown>_privec_<x name>_<y name>_<z name>` (z written as `0.0`
   in 2D).

## Example

```
control_print_gmsh                       20  -yes
control_print_gmsh_dummy                 20  -yes
control_print_gmsh_element_data          20  -yes
control_print_gmsh_node_type             20  -node
control_timestep                         20  0.001 0.04
```

Produces `<base>.msh`; open it in Gmsh or read with
`meshio.read("base.msh")`.

Tests: `validation-suite/test-2026/control_print_gmsh_layout1` (2D),
`control_print_gmsh_layout2` (3D), `control_print_gmsh_files1` (names,
append, step tags), `control_print_gmsh_derivatives1`.

## Differences with the Professional version

Following the Professional since C27 (owner 2026-11-25). Professional
conventions kept on purpose: node / element numbers as Gmsh ids (a node 0
gives the id 0, which Gmsh does not accept), dummy ids = highest element
number + node number (they can coincide with an element id), and
`$PhysicalNames` lines `g g "group_g"` (the group number is also written
as the physical dimension).

Professional defects not copied (class D):

- quad8: written in the Gmsh node order; the Professional reuses the quad4
  map. (The GNU input converts quad8 to quad9, so it is written as quad9.)
- `derivatives`: `node_<dof>_rhside` holds the right-hand side of the
  primary unknown; the Professional reads it with the full unknown index
  (shifted values, 0 for the temperature).
- 2D `beam_rotation`: the `_z` prescribed flag is written; the
  Professional drops it.
- `control_print_gmsh_element_data -no`: one value set per element node
  in Gmsh node order; the Professional writes the integration points as
  nodes and the flux component by component.

GNU additions: the name `control_print_gmsh_node_method` and the switch
`-separate` (acts as `-yes`), which the Professional rejects.

Interface elements (groups with `group_interface -yes`) are written as
their side-1 entity, as the Professional (since 2026-12-09, C168): a 2D
`-quad4` interface as a 2-node line, a `-hex8` interface as the quad4 of
its first four nodes (`-quad6` -> 3-node line, `-prism6` -> tria3,
`-prism12` -> tria6, `-hex18` -> quad9 by the same rule, not probed).
`node_boundary` covers `-prism6` and `-quad6` meshes and is written also
when no element of the mesh is a Gmsh element (a `-quad6` mesh), as the
Professional (tests `control_print_gmsh_interface1`,
`control_print_gmsh_interface_prism6_1`).

Since C168 (2026-12-09), as the Professional 02-08-2026:

- `-prism15` / `-prism18` elements (types 18 / 13, Gmsh node order;
  tests `control_print_gmsh_prism15_1`, `_prism18_1`).
- `node_force_edge`: per node the sum of the `force_edge` values whose
  geometry holds the node (the value as given, not integrated; test
  `control_print_gmsh_force_edge1`).
- The interface views `element_interface_strain_n` / `_t1` / `_t2`,
  `_strain_average_*`, `_stress_*`, `_stress_average_*`: the
  `element_interface_<strain|stress>_average` component times that
  interface direction (3 components; `_t2` in 3D only).
- `node_boundary` of bar3 and tet10 meshes.

Still differing: `node_bounda_force` is not written: the Professional
writes it, but its record stays zero while the `bounda_force` is
applied (probes c168), class D C168-GMSH-VIEWS; the non-average interface views repeat the
average value (the Professional reads its nodal
`element_interface_strain` / `_stress`, which is zero in a 2D probe while
the strain is not, class D C168-INTERFACE-VIEW-NODAL).
