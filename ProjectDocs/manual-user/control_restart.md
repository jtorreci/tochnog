# control_restart

## Description

`control_restart index -yes` restarts the calculation at the start of
control index `index` from the initial state (manual Professional
6.368):

- the mesh is the undeformed mesh (`node` reset to the start
  coordinates of the current, possibly refined, mesh);
- the nodal dofs (`node_dof`) are reset to their initial values;
- `time_current` is reset to the initial time;
- the integration-point state (stresses, strains, plastic strains,
  history variables kept per integration point in `element_intpnt_dof`) is
  rebuilt from the reset nodal dofs (since F4 T6c, 2026-10-11).

This lets you calculate path dependent behaviour (plasticity, damage)
completely from the start, typically on a mesh refined by an earlier
`control_refine_locally` pass.

Before F4 T6c the GNU kept the old integration-point state after a
restart: a run restarted after loading continued from the loaded
stresses (an elastic probe gave sigyy +52.08 instead of -52.08).

## Usage

```
control_restart  index  -yes
```

| parameter | meaning |
|---|---|
| `index` | control index at whose start the restart is done |
| `-yes` / `-no` | restart or not |

## Example

Unit quad4, top edge pushed down with vely -1e-2, Drucker-Prager
(`validation-suite/test-2026/control_restart_reset_ip1.dat`):

```
control_timestep 10 0.1 1.0
control_restart 20 -yes
control_timestep 30 0.1 0.5
```

The result at t 0.5 equals a fresh 0.5 run (Professional 02-08-2026):
sigyy -24.1835 at node 4. The elastic copy (`control_restart_reset_ip2`)
gives sigyy -52.0833, eptyy -5e-3.

## What is reset and what is kept

Reset with the integration-point state (= Professional 02-08-2026):

- the continuum stresses, strains and history variables;
- the damage state (`materi_damage`): the damage and the stored
  effective stress start again from zero, so a restarted damage run
  equals a fresh run (`control_restart_damage1`: sigxx 3852657.68538,
  dam 0.451188363906; before 2026-11-30 the GNU kept the effective stress
  and gave three times that stress).

Kept over a restart by both programs (element history outside the
integration points):

- `element_truss_force` (probe 1.5 in both);
- the interface history (normal/shear stress -1.5 / 1.5 after a restart
  vs -0.5 / 0.5 in a fresh run), `control_restart_interface_history1`;
- the spring force (0.15 vs 0.05, `-total_linear` and `-updated`),
  `control_restart_spring_history1`;
- the contact-spring force (-0.867347 / 0.340237 after a restart vs
  -0.357143 / 0.192308 in a fresh run), `control_restart_contact_spring_history1`;
- the tendon strain and stress (GNU only: the Professional 02-08-2026
  has no tendons; kept as the truss force).

The undrained pressure equals the Professional (probe).

## Differences with the Professional version

- The Professional writes the step counters `number_steps`,
  `number_timesteps` (steps of the last `control_timestep` index, so it
  starts again at every index, with or without a restart),
  `number_timesteps_total` and `number_iterations`; the GNU has none of
  them (output only, DIVERGENCES class B C156-STEP-COUNTERS).
