# control_print_gmsh

## Implementation

- **Output**: `print_gmsh()` in `print_gm.cc` (same file as `print_gmv`).
  Invoked from the control loop in `top.cc`
  (`db_active_index(CONTROL_PRINT_GMSH, icontrol)` && `ival[0]!=-NO`) and
  at the end of the run by `print_gmsh_calculation` (`miscel.cc`,
  `print_gmsh(-1, -YES)`).
- **Keywords** in `database.cc` (data_class CONTROL):
  `control_print_gmsh`, `control_print_gmsh_dummy`,
  `control_print_gmsh_element_data`, `control_print_gmsh_node_method`.
- **Layout** (BACKLOG C27, owner 2026-11-25): the Tochnog Professional
  02-08-2026 layout, measured byte-level on Professional probes. Written
  with `fprintf` and `%.12e`; value lines `"id v v v \n"` (trailing
  space) except the scalar record blocks `node_bounda_dof_<scalar dof>`,
  `node_boundary` and the post_calcul blocks (`"id v\n"`).
- **Files**: `-yes` / end of run -> `<base>.msh` (static counter
  `gmsh_yes_prints`: the first print of the run opens with `"w"`, later
  ones append `$Comments` + data). `-separate_index` ->
  `<base>_%03ld.msh`, `-separate_sequential` -> `<base>_%04ld.msh` (static
  counter over all indices), both with mesh. Step tag = previous prints
  into the same file. Any other accepted switch acts as `-yes`.
- **No renumbering**: the writer reads `VERSION_NORMAL` directly (the old
  `renumbering(VERSION_PRINT, ...)` compacted the node numbers and left
  node-indexed records such as `NODE_BOUNDED` / `NODE_RHSIDE` behind).
  Ids are the Tochnog numbers; dummy id = `db_highest_index(ELEMENT)` +
  node.
- **Element maps**: `gmsh_element_type()` (type number + 0-based node
  order per Tochnog element). quad8 uses the correct Gmsh order
  `0 2 7 5 1 4 6 3` (the GNU input converts quad8 to quad9, so in practice
  quad9 is written).
- **Dofs**: `gmsh_dof_count()` groups consecutive primary unknowns of the
  same `dof_type`; `gmsh_dof_ncomp()` gives 1 / 3 / 9 components (vector:
  3 with 0 padding; matrix: full 3x3 from the 6 Voigt slots through
  `stress_indx`; `beam_rotation`: always 3, the single 2D unknown rotz in
  z). `gmsh_dof_values()` reads a record at a stride (`nder` for
  `NODE_DOF` and `ELEMENT_INTPNT_DOF`, 1 for the primary-only
  `NODE_RHSIDE` / `NODE_BOUNDED`).
- **Blocks** (order of the Professional): node_bounda_dof (families
  materi_velocity, beam_rotation, condif_temperature, groundflow_pressure,
  then the other principal dofs; `NODE_BOUNDED[ipuknwn]`), node_boundary,
  element_beam_* (`ELEMENT_BEAM_FORCE_MOMENT` local end values,
  `(-end1 + end2)/2` times the row of `ELEMENT_BEAM_DIRECTION`),
  element_flux_temperature, element_group, element_truss_force / _strain
  (`ELEMENT_TRUSS_FORCE` / `_STRAIN` times `ELEMENT_TRUSS_DIRECTION`),
  node_<dof>, node_<principal dof>_rhside, element_<dof>
  (`DOF_ELEMENT_DOF` -yes: unweighted mean of `ELEMENT_INTPNT_DOF` over
  `ELEMENT_INTPNT_NPOINT` points; mean of the element nodes' `NODE_DOF`
  without that record), post_calcul (`NODE_DOF_CALCUL`, name
  `node_<unknown>_<operator>_<post_calcul_names>` from
  `POST_CALCUL_UNKNOWN_OPERAT`).
- **element_flux_temperature**: new record `ELEMENT_FLUX_TEMPERATURE`
  (`database.cc`, enum in `tochnog.h` / `tochnog-mod.h`, Professional
  record name), `npoint*ndim` values = `-conductivity * grad(temp)` per
  integration point, filled by `elem()` (`elem.cc`, in the `-condif`
  branch of the type loop, conductivity through `get_group_data`) and
  PUT in `VERSION_NORMAL` next to `ELEMENT_STRAINENERGY`; allocated in
  `top.cc` (`db_allocate`, parallel element loop) when
  `condif_temperature` is active. The gmsh block is the mean over the
  points.
- **node_boundary**: the `NODE_BOUNDARY` records when they exist, else
  `mesh_boundary_nodes()` (`area.cc`, the computation of
  `mesh_boundary_set()` split out so it can run without writing records).
  Written only when the mesh has side-bearing elements and an element is
  written.

## Interface elements (C168, 2026-12-09)

`gmsh_element_type_of( element, name, &order )` wraps
`gmsh_element_type()`: an element whose group has `group_interface -yes`
is written as its side-1 entity (`-quad4` -> line, `-quad6` -> 3-node
line, `-prism6` -> tria3, `-prism12` -> tria6, `-hex8` -> quad4,
`-hex18` -> quad9; the first nodes of the record in Gmsh order), as the
Professional 02-08-2026 (probes c168: 2D quad4 interface and
`other/extrude2`, `$Elements` equal). `node_boundary` no longer needs a
written element (Professional: written for a `-quad6` mesh).

## Design decisions

- Professional conventions copied: Tochnog numbers as ids, dummy id =
  highest element + node, `$PhysicalNames` `g g "group_g"` for the groups
  with `group_type`.
- Professional defects not copied (class D): quad8 node order; rhside
  index with `derivatives` (the Professional reads node_rhside, which is
  primary-only, with `ipuknwn*nder`); 2D beam_rotation_z bounda flag;
  `$ElementNodeData` layout (GNU: per written element node, node-major,
  the element value repeated).
- GNU additions kept: `control_print_gmsh_node_method`, `-separate`.

## Pending

- `node_bounda_force` (the Professional prints the prescribed bounda_force
  components per node; GNU keeps no per-node record of them).
- `node_boundary` for element types without a side table (bar3, tet10,
  ...); `-prism6` and the two side sets of `-quad6` are taken since
  2026-12-09 through `mesh_boundary_sides()` (area.cc, C168).
- `node_force_edge` and the Professional interface views
  (`element_interface_strain_n` / `_t1` / `_t2` and the `_average`,
  stress variants: element value times the interface direction; the
  non-average ones read the nodal `element_interface_strain` /
  `_stress` records the GNU does not have).
- post_calcul naming verified on one Professional probe only
  (`-groundflow_pressure -total_pressure`); vector post_calcul results
  are written one scalar block per entry.
- Element types not written: bar4, quad16 (as the Professional), quad6,
  hex18/20/64, prism12/15/18, springs, interfaces.
- meshio 5.3.5 has a known incompatibility reading Gmsh 2.2 `$NodeData`
  integer tags; Gmsh 4.x reads the files correctly.
