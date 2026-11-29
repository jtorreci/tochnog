# C46c: control_mesh_rotate sweeps a 2D run into a 3D run

Objective: `control_mesh_rotate` in a 2D (axisymmetric) run generates a complete 3D input from the 2D database and
runs it. Branch `dev/user-manual` (T13 class B triage, item C46c). Delivery: ask-on-risk, work-unit commits.
Runner: `scripts/build_safe.sh` (suite), focused probes against the Professional 02-08-2026 binary.

## Specs

- S1 (L1, L2) "¿no es más fácil lanzar internamente un problema 3D en el que la malla resulte de la extrusión 3D o
  la rotación del problema original? Así no hay que tocar casi nada". At `control_mesh_rotate` the 2D run writes a
  3D input and the calculation continues as a new 3D run; `ndim` never changes inside one run.
- S2 (L3) Owner decision ("vamos por ahí"): the generated 3D input is complete: swept mesh, rotated `node_dof` with
  the axis nodes resolved, material groups copied without `group_axisymmetric`, the remaining control indices.
  It is also kept as a file. Improvement over the Professional (which keeps only mesh + node_dof and stops
  calculating, with wrong axis-node values), documented as class D.
- S3 (L4) "esos registros son los que deben generarse automáticamente a partir de la instrucción de rotación.
  Probablemente es buena idea generar un archivo 3D e incluirlo en el principal con la inicializaicón los materiales
  y los grupos, pero no sé qué ventaja tiene que sea el usuario el que lo escriba, cuando tenemos todos los datos".
  The dimension-dependent records are translated automatically: geometries -> `geometry_list` of the swept nodes;
  `bounda_dof` -vely -> -velz, -velx on the axis -> -velx -vely, radial -velx off the axis -> inclined constraint
  n = (cos t, sin t); symmetry on the cut planes when the angle < 360; `force_gravity` (g_r, g_y) -> (0, 0, g_y);
  later stage: edge/volume forces with the axisymmetric scale checked. A record that cannot be translated stops
  the run with an error naming it (never silently dropped). Layout: main `<base>_rotate3d.dat` (initialisation,
  materials, groups, controls) that includes the generated `<base>_rotate3d_mesh.dat`.
- S4 (L5) "así sí": staged plan approved.

## Tasks

| ID | S# | route | status | commit |
|---|---|---|---|---|
| T1 | S1, S2 | inline | done: generator + exec, mesh/node_dof = Pro rotate1 (5e-11), integration points from the 2D points; mesh_rotate_sweep1, _sweep_error1; suite 1593 OK | pending commit |
| T2 | S3 | inline | done: geometry -> geometry_list, bounda_dof (axial -> z, radial -> bounda_dof_cylindrical), cut planes (mpc at a non-90 angle); mesh_rotate_bounda1, _intpnt1 | pending commit |
| T3 | S3 | inline | done: force_gravity, force_element_edge / _normal / _volume (+ geometry, time); area.cc prism6 faces; mesh_rotate_force1, _force_prism1, _force_error1 | pending commit |
| T4 | S2, S3 | inline | done: user/dev pages, DIVERGENCES C46c-ROTATE-SWEEP (class D), BACKLOG C46c resolved + C155, SEGUIMIENTO, logbook L75 | pending commit |

## Log

- L1 2026-11-29 (owner): "¿no es más fácil lanzar internamente un problema 3D en el que la malla resulte de la
  extrusión 3D o la rotación del problema original? Así no hay que tocar casi nada".
- L2 2026-11-29 Pro measured (scratch c46c, consent "si" for other/rotate1): rotate1 -> 5 prism6 over 180 deg with
  10 segments per 360; theta 0 nodes keep numbers 1-4, copies 6,8,...,24 (axis nodes merged). With a 2D step
  before the rotate, node_dof is transferred rotated (node 6 at 36 deg: disx = 3.3193e-4 cos 36); groups, bounda and
  controls are dropped, time reset to 0, the 3D control_timestep after it computes nothing; axis node 3 gets
  disx 4.3e-4 and sigxx -0.01 (wrong).
- L3 2026-11-29 (owner): "vamos por ahí. Lo del Pro, sinceramente, me parece un poco chapuza".
- L4 2026-11-29 (owner): "pero si el usuario lo escribe perdemos la ventaja de generarlo por rotación. Creo que esos
  registros son los que deben generarse automáticamente a partir de la instrucción de rotación. Probablemente es
  buena idea generar un archivo 3D e incluirlo en el principal con la inicializaicón los materiales y los grupos,
  pero no sé qué ventaja tiene que sea el usuario el que lo escriba, cuando tenemos todos los datos".
- L5 2026-11-29 (owner): "así sí".
- L6 2026-11-29 T1: rotate1 mesh = Pro; r3 probe node_dof = Pro 5e-11 (vectors and tensors). Differential: 2D
  control_mesh_rotate_angle alone and 3D control_mesh_rotate unchanged vs base (dbs and output identical).
- L7 2026-11-29 T2: homogeneous cylinder 2D vs 3D exact (radial cylindrical + 60 deg mpc plane 5e-14). Non-homogeneous
  (inner half of the top pushed): first 9 % off; cause = the 3D run re-initialised the integration points from the nodal
  projection (no element_dof_initialised record), fixed by transferring the 2D points + the marker: 288 segments
  0.008897081 vs 2D 0.008897074. Full 360 sweep: rigid z rotation unrestrained, direct solver gives vely ~1e-17 (noted).
- L8 2026-11-29 T3: gravity 3D = 2D (3e-4), outer pressure exact; ring axial edge load differs from 2D 28/12/6 % with
  2/4/8 elements, converging together: 2D axisymmetric edge loads are lumped at the node radius (area.cc) -> BACKLOG
  C155. prism6 faces: area.cc stopped with "prism6 not available for force_element_edge" for any prism6 in the mesh;
  added the two-pass prism6 faces and the face-size dispatch of the 3D face area.
