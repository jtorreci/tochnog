# control_timestep — developer

## Default equilibrium iterations

`top.cc`, default iterations block (before `control_timestep_iterations`
is read): 2; 3 with active mpc (C41) or `control_mesh_delete_geometry` at
the index (C145); 4 when `groundflow_pressure` is on and
`materi_groundflow_coupled()` (`groundfl.cc`) finds an element group whose
`GROUP_TYPE` holds both `-MATERI` and `-GROUNDFLOW` (C178, 2026-12-10). The
count is the Professional 02-08-2026 `number_iterations` of the `.dbs`
(the same semantics in both programs, C156). Test
`default_iterations_groundflow1`.

## Start guess of a control index (C178, 2026-12-10)

`top.cc`, right after `db_version_copy( VERSION_NORMAL, VERSION_NEW )` at
the start of a step: when `icontrol` differs from the index of the
previous step (static `first_step_last_icontrol`) and a previous step
exists, the velocities
(`vel_indx + idim*nder`) of every `NODE_DOF` in VERSION_NEW are set to 0.
The old velocity stays in VERSION_NORMAL. Later steps of the same index
keep the previous velocity as the start of the iterations (the GNU
adds each solution to `node_dof_new`). Matches the Professional
02-08-2026 bit for bit on the tutorial_3 cuts tJ / t3n300s (1e-12, 4.7e-4
apart before). Tests `contact_spring_friction_control_start1` /
`_start2`.

The first time step of the run keeps the input velocities (initial
conditions: `contact_element_target_boundary1` and the other contact
tests with an initial `node_dof` velocity are = Professional only so).
Only with `materi_velocity` (without it `vel_indx` is not a dof).

Hardcoded: the rule applies to the velocity dofs only, and to every
control index with a time step (also `control_timestep` indices that
follow a restart).

## Pending

- The relation to `timestep_predict_velocity` (6.1089, PARTIAL in the
  GNU) is not measured: the Professional default seems to be the
  previous velocity inside an index and zero at a new index.
