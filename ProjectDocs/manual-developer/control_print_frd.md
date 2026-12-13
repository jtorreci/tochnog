# control_print_frd

## Implementación

- **Output**: `print_frd()` in `print_fr.cc`, invoked from the control
  loop in `top.cc` (`db_active_index(CONTROL_PRINT_FRD, icontrol)` &&
  `ival[0]!=-NO`). `print_frd_end()` (called from `exit_tn`, `miscel.cc`)
  appends ` 9999` to the `-yes` file of the run.
- **Keywords** in `database.cc` (data_class CONTROL): `control_print_frd`,
  `control_print_frd_freecad`, `control_print_frd_prepomax`.
- **Layout** (BACKLOG C27, 2026-11-25): measured on the Professional
  02-08-2026 and reproduced byte for byte, except for the class D items of
  DIVERGENCES C27-FRD (see the header comment of `print_fr.cc`). The
  measurement notes (probe inputs, Pro outputs, the full printf formats)
  were made in a scratch directory; the formats are in the code:
  reals `v<0 ? "%12.5e" : " %11.5e"` (`frd_real`), `1PSTEP%14s%12ld%12ld%12ld`,
  `100CL%5d<time>%12ld%20s%2d%5d%10s%2d`, ` -4  %-8s%5ld%5ld`,
  ` -5  %-8s%5ld%5ld%5ld%5ld`.
- **No renumbering**: nodes and elements are written with their Tochnog
  numbers from `VERSION_NORMAL` (the Professional keeps them too).
- **State of the `-yes` file** (statics in `print_fr.cc`): file name,
  running block counter, last control index, print number of the index
  (`incr`) and number of indices printed (`step`). The first `-yes` print
  of the run opens the file with `"w"`.
- **Elements**: `frd_element()` maps a Tochnog element to its frd type and
  linear corner nodes; unknown types return 0 and are skipped.
- **Dof blocks**: a loop per kind (scalar, vector, matrix) over the
  primary unknowns (value entries only, `iuknwn = ipuknwn*nder`); a dof
  spans the consecutive primary unknowns with the same `dof_type`.
  `beam_rotation` is written as a vector (2D: `rotz` as the third
  component). Matrices in the CalculiX order xx yy zz xy yz zx via
  `stress_indx`.
- **Record blocks**: `BOUNDA_*` from `NODE_BOUNDED` (indexed by primary
  unknown; a velocity component counts as prescribed when the velocity or
  the displacement is bounded), `BOUNDARY` from `NODE_BOUNDARY` or, when
  that record does not exist, from `mesh_boundary_nodes()` (`area.cc`,
  shared with `mesh_boundary_set`), `FORCE_GR` from `FORCE_GRAVITY` and
  `GROUP_MATERI_DENSITY` (plain average over the elements of a node,
  `print_force_gravity_nodal()`, shared with the gmsh `node_force_gravity`),
  `REACTION` from `NODE_RHSIDE` (indexed by primary unknown).
- **post_calcul**: one scalar block per `post_calcul_names` entry, values
  `NODE_DOF_CALCUL[icalcul]`.

## Diseño / decisiones

- Owner 2026-11-25: follow the Professional layout except its derivative
  blocks; proven Professional defects that give wrong data (matrix column
  swap, 3C count, tria6 with 4 nodes, negative zero) are not copied
  (DIVERGENCES C27-FRD, class D).
- `-yes_sequential` is rejected at input (as by the Professional).

## Tests

- `test-2026/control_print_frd_layout1..7`: `pro_files_check` in
  `scripts/build_safe.sh` compares the md5 of the print files with the
  Professional digest (`1UDATE`/`1UTIME` lines left out). `_layout2` has
  `derivatives` and must equal the Professional output without them.
- `test-2026/control_print_frd_matrix1`: 3D shear, sigxz under `S13`.
- `print_frd_gmsh_dof_loop1`, `freq_timeint`, `freq_timestep`,
  `print_frd_prepomax*`, `print_frd_freecad*`: older checks, adapted.

## Pendiente

- `BOUNDARY` for tet10/prism18 meshes: `element_normal_sides` does not
  cover these elements (the Professional marks their boundary nodes).
- Not measured: hex20, prism15, quad6, bar3, contact elements; FORCE_GR
  weighting with unequal element volumes; a mesh change between prints.
