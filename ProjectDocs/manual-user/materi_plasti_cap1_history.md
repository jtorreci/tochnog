# materi_plasti_cap1_history

## Description

`materi_plasti_cap1_history` (manual Professional 4.17) is an
initialization option that adds a **scalar history variable** to
the node_dof records for the cap1 plasticity models (dof name `c1his`,
as the Professional; since C68b, 2026-11-28, before `pc`):

> "The history variable pc for the cap1 plasticity models is added to
> the node_dof records. You need to give an initial value for it in the
> node_dof records."

Its consumer is [`group_materi_plasti_cap1`](group_materi_plasti_cap1.md)
(manual 6.691): its magnitude `pc = |c1his|` is the position of the cap along the p axis
(`p*c = pc + c*cot(phi)`), it hardens with the cap plastic volumetric
strain and stays constant during unloading/reloading.

## Uso

In the initialization part, together with the mechanical dofs:

```
materi_velocity
materi_velocity_integrated
materi_strain_total
materi_strain_plasti
materi_plasti_cap1_history
materi_stress
```

The initial value is given via `node_dof`. The record holds **one value
per unknown slot** (with `derivatives` each physical dof occupies
`1 + ndim + 1` slots, so a 3D run needs `nuknwn = npuknwn*5` values;
the dof basename is `c1his` — position 18 for the initia list above):

```
node_dof -ra -from 1 -to 8 -ra
        0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0
        0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0
        0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0
        100 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0
        0 0 0 0 0 0 0 0 0 0
```

(`pc = 100` in the primary slot of the 19th physical dof; the other
slots are the spatial/time derivatives, zero.)

The sign of the initial value does not matter: `100` and `-100` give the
same result. The stored and printed value is `c1his = -pc <= 0`
(compression negative, as the stresses), equal to the Professional
02-08-2026. The initial value only reaches the integration points with
`global_element_dof_from_node_dof -yes` (C100; without it both programs
start from `pc = 0`).

## Parámetros

| Record | Meaning |
|--------|---------|
| `materi_plasti_cap1_history` | Adds the scalar hardening variable `c1his` (= -pc) of the cap1 models to the node_dof records. |

## Física

`pc` evolves with the cap plastic volumetric strain rate (inverted from
the manual rate form):

```
pc_dot = eps_p_cv_dot * K_ref/(lambda_star/kappa_star - 1)
         * ((pc + c*cot(phi))/p_ref)^m
```

The increment of the step is `deps_p_cv = -trace(inc_epp)` (positive in
compression, clamped to >= 0), so `pc` grows during cap compression and
stays put during unloading (elastic steps have no plastic strain) and
during dilation.

## Validation

- `mcap1.dat`: `pc` starts at 100, stays at 100 during the
  elastic phase, grows 0.5/step during the 20 plastic steps to
  `pc = 109.9996` (analytic discrete fixed point 110.0, exact) and
  STAYS at that value during the 5-step elastic unload (target
  `-c1his -110.4 ± 2.5`).
- `test-2026/cap1_c1his_analytic1.dat` and `cap1_c1his_negative1.dat`
  (C68b): one hex8 in isotropic compression, initial value `100` and
  `-100`; analytic `sigxx = c1his = -214.996` at 1e-3.

## Notas

- The initia is **required** by `group_materi_plasti_cap1` (the data
  check fails without it; the plasti block also exits with an error).
- The dof basename is `c1his` (usable in `target_item`/`post_point_dof`
  and in plotting); after each step the nodal value is set to
  `-|c1his|`, so it is never positive.

## Integration-point state (C68, 2026-10-12)

`materi_plasti_cap1_history` is kept per integration point between steps (Professional manual
4.17), as the hardening parameter `kap`. The node values printed by
`node_dof` are a recovery (averaging) of the integration-point values
with the same weights as the strains; the constitutive update always
uses the integration-point value. Before 2026-10-12 GNU fed the averaged
node value back into the update, which smeared the history across
elements (up to 19 % off the Professional in the reactions of a small
damage test). For cap1 this follows the manual; it is not verified against the Professional on a non-uniform field, because the Professional hardening lags one step (C68b below).

## Differences with the Professional version

- **cap1 hardening lag** (C68b, class D, owner decision 2026-11-28): the
  Professional 02-08-2026 returns the stress to the cap of the
  start-of-step `c1his` and only then updates it, so after a plastic
  step the stress lies inside the cap and the result depends on the
  time step (first order). GNU hardens implicitly and does not depend
  on it. Isotropic test above: Professional `sigxx` -203.746 (dt 1),
  -213.871 (dt 0.1), -214.883 (dt 0.01); GNU -214.996 for every dt, the
  analytic value. The earlier "c1his -17 vs pc 108, reactions 6x" was a
  probe without `global_element_dof_from_node_dof -yes` (the
  Professional started from 0) and the opposite sign convention; the
  name and the sign now equal the Professional. Index:
  [DIVERGENCES-PROFESSIONAL.md](../DIVERGENCES-PROFESSIONAL.md).
