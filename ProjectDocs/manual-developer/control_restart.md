# control_restart

## Where

- `restart.cc`, `restart()`: called from `top.cc` (control-index start,
  after `refine_locally()` and before `unknown_reset()`).
- `restart.cc`, `restart_reset_element_state()` (static, F4 T6c).

## Implementation

For `control_restart -yes` at the current control index, `restart()`:

1. copies `time_current` from `VERSION_START` to `VERSION_NORMAL`;
2. `db_copy( NODE_START_REFINED, NODE )` and
   `db_copy( NODE_DOF_START_REFINED, NODE_DOF )` (start coordinates and
   dofs of the current refined mesh, written in `top.cc`);
3. `restart_reset_element_state()`: sets `ELEMENT_DOF_INITIALISED` to 0
   for every active element in `VERSION_NORMAL` and, when the version
   exists, `VERSION_NEW`, and zeroes the element's
   `ELEMENT_INTPNT_MATERI_STRESS_EFFECTIVE` (damage effective stress,
   flag + 6 stresses per point, read by `materi.cc` as the old effective
   stress when the flag is set) in both versions. The record is zeroed,
   not deleted: it is pre-allocated in `top.cc` outside the parallel
   element loop (C58, 2026-11-30; before, a restarted damage run gave
   three times the stress of a fresh run).

With `options_element_dof -yes` (default, `initia.cc`) `elem.cc`
restores the remembered integration-point stress/strain/history block
from `ELEMENT_INTPNT_DOF` only when `element_dof_initialised` is set; with the
flag cleared the IP values are interpolated from the (reset) nodal dofs,
which gives a fresh integration-point state. `top.cc` sets the flag back
to 1 after the first accepted step. This mirrors the Professional, which
deletes `element_dof` / `element_intpnt_dof` on a restart.

Verification (F4 T6c): `validation-suite/test-2026/control_restart_reset_ip1`
(Drucker-Prager) and `_ip2` (elastic), targets = Professional 02-08-2026;
RED on the old binary (rc 1, sigyy sign flipped), GREEN after the fix.

## Element state outside the integration-point dofs

Kept over a restart, = Professional 02-08-2026 (probes; the Professional
keeps the same histories):

- `ELEMENT_TRUSS_FORCE` (probe 1.5 in both).
- Interface (`ELEMENT_INTERFACE_STRAIN_NORMAL`, `_FORCE_NORM`,
  `_FORCE_TANG`, `_INTPNT_STRESS`, tension status): -1.5 / 1.5 after a
  restart, fresh run -0.5 / 0.5; `test-2026/control_restart_interface_history1`.
- Spring (`ELEMENT_SPRING_FORCE`, `-total_linear` and `-updated`): 0.15
  vs 0.05; `control_restart_spring_history1`.
- Contact spring (`ELEMENT_CONTACTSPRING_FORCE`): -0.867347 / 0.340237
  after a restart, fresh run -0.357143 / 0.192308 (2026-11-30);
  `control_restart_contact_spring_history1`.
- Tendon (`ELEMENT_TENDON_STRAIN/_STRESS`): kept (probe 0.015 / 1500 vs
  fresh 0.005 / 500). No Professional reference: the 02-08-2026 binary
  does not know `tendon` or `tendon_elasti`. Kept as the truss force.
- `ELEMENT_INTPNT_MATERI_UNDRAINED_PRESSURE`: result = Professional
  (probe -9.75297 in both).

Reset: `ELEMENT_INTPNT_MATERI_STRESS_EFFECTIVE` (above);
`control_restart_damage1` (sigxx 3852657.68538, dam 0.451188363906 =
Professional = fresh run).

Side findings (not restart): the Professional writes
`element_spring_strain` and `element_contact_spring_strain` records the
GNU lacks; the GNU `element_interface_intpnt_strain` holds the last
step's increment (C152); the Professional step counters `number_steps`,
`number_timesteps` (steps of the last `control_timestep` index, not a
restart reset), `number_timesteps_total`, `number_iterations` were absent
in the GNU (C156, implemented 2026-12-03: [number_steps](number_steps.md)).

## Pending refactorings

- `ELEMENT_DOF_INITIALISED` is a 0/1 integer flag per element; the reset
  relies on `elem.cc` interpolation semantics rather than an explicit
  "fresh state" API.
