# group_materi_elasti_lade (developer)

## Implementation

- `stress.cc`, `set_stress()`, Lade block (`GROUP_MATERI_ELASTI_LADE`):
  the elastic stiffness `C` gets the Lade tangent of the end-of-step
  stress. A local fixed point (at most 50 passes, relative change
  1e-12 of the stress norm) iterates
  `sig = new_sig + C_lade(sig) : inc_ept`, starting from `new_sig`, which
  is still the old (rotated) stress at this point of `set_stress()`.
  The converged `Clade` is added to `C` (then copied to `Cmem`).
- `stress.cc`, plasticity loop, before the membrane iterations (C119,
  2026-12-10): with a nonzero `inc_epp` the fixed point is repeated on
  `sig = rotated_old_sig + C(sig) : inc_epe` (`C = C_no_lade + Clade`,
  `C_no_lade` saved before the Lade block, `lade_active` flag), so the
  stress of every return iteration uses the modulus of the returned
  stress. Elastic points (`inc_epp` zero) keep the first fixed point
  bit for bit. Incremental formulation only (`formulation!=TOTAL`).
- `stress.cc`, plasticity loop, converged rate-independent return (C119,
  2026-12-13): the elastic trial that gives the flow direction
  (`test_sig` of `plasti_iter` 1, `GET_FLOW_RULE_GRAD`) must use the Lade
  stiffness of the END-of-step (returned) stress. When a single-surface
  return has converged (`f<EPS_F`) and `lade_active`, the return is
  repeated from the elastic trial: `plasti_found`, `plasti_iter`,
  `lambda` and `total_inc_epp` are reset and `C` keeps the stiffness of
  the returned stress (iteration 1 has `inc_epp` 0, so the block above
  does not touch it). The passes end when the unit flow direction changes
  by at most `EPS_LADE_DIR` 1e-13 (`array_distance`) or after
  `MAX_LADE_DIR_PASS` 50 passes; two or three passes on diprisc1.
  Only for `plasti_type==GROUP_MATERI_PLASTI_DIPRISCO`, the law measured
  on the Professional: with Lade + Mohr-Coulomb the direction alternates
  between corner planes and never settles, every update ran the 50
  passes (13x CPU) and the passes share `total_plasti_iter` with
  `max_plasti_iter`, so 48 updates of an associated case ended
  unconverged and further from the Professional (verifier probes,
  2026-12-13; test `group_materi_elasti_lade_mohr_coul1` pins the GNU
  result without the passes). Von Mises and Drucker-Prager with Lade are
  also left without them (von Mises moved closer to the Professional,
  5e-7 -> 3e-9, Drucker-Prager unchanged: no evidence to extend).
  Excluded as well: viscoplastic returns, multi-surface restarts
  (`surface_restart`), the total formulation. Without Lade elasticity the
  loop is untouched (bit-identical for every other law).
- `elasti.cc`, `C_matrix_lade()`: unchanged. It ADDS to the tensor it
  receives, so every pass starts from a zeroed `Clade`. It is called with
  the mean stress (`trace/3`) as its `I1` argument, as before; the
  Professional values are matched with that convention.

## Evidence (C119, 2026-12-09)

The rig of Professional `other/diprisc1` without di Prisco, t 0.004:
node 1 sigxx at dt 1e-5 / 1e-6 / 1e-7. Professional 16.37057 / 16.09453 /
16.06707. GNU with the old start-of-step modulus: 15.76053 / 16.03353 /
16.06097, so the gap fell by a factor 10 for every factor 10 in dt and
had the opposite sign. With the end-of-step modulus the GNU gives
16.37057393 / 16.09453368. Evaluating the modulus with the stress of the
current global iteration gives the same elastic result, but depends on
the iteration count, so the local fixed point was kept.

## Evidence of the return modulus (C119, 2026-12-10)

diprisc1 (loose data, dt 1e-5, scratch probe c119b), node 1 sigxx minus
the Professional 02-08-2026 after 1 / 2 / 10 / 60 / 400 steps: before
2.3e-5 / 8.5e-5 / 2.4e-3 / 3.0e-2 / 2.4e-2 (old value at 400 steps from
the 2026-12-09 note), now -5e-7 / -4.5e-6 / 1.4e-5 / 5.1e-3 / 1.9e-2.
The first step now differs only by the return tolerance (Professional
f = -1.3e-8 on the step-start surface, GNU +1.4e-10). A Lade modulus
from the stress of the previous global iteration (the C151 rule of the
hardening variables) was tried and is not better (2.2e-2 at 400 steps).
Test `diprisco_lade_return1` (10 steps, tolerance 5e-4).

## Evidence of the trial stiffness (C119, 2026-12-13)

One-step probes on diprisc1 (loose data): both programs restart from the
Professional state after 19 steps (`control_reset_dof` of the stress,
plastic strain and the 11 history values; the Professional reproduces its
own continuous run to 1e-11 and does not depend on the earlier steps or
on the global iteration count beyond 1e-7). Ratio of the eppxx / eppyy
increments: Professional 0.4170339889, GNU before 0.4170002308; the
gradient (step 1e-2) at `sig_old + C(sig_end) : inc_ept` gives
0.4170339852 (python model and the new GNU), while the trial stiffness of
the trial stress gives 0.4170002, of the start stress 0.4170103. The
di Prisco gradient depends only on the stress and the normalised chi
(rc and beta drop out). The Professional `plasti_rule` was decoded: same
yield / flow functions (constants sqrt 3, 2.25, 9, 2.7, 1e-5, 1e-8), same
central differences with step `max(1e-8, 0.01 |sig|)` over the 9
components, followed by a `matrix_symmetrize` of the direction (no effect
on symmetric stresses; the GNU does not symmetrise).

Result at t 0.004 (node 1 sigxx / sigyy / dipriscohis10), loose: GNU
-28.0064450 / -60.5533412 / -192.7884681, Professional -28.0064401 /
-60.5533305 / -192.7884761 (before -28.00912 / -60.55691 / -192.78442);
dense: GNU -22.5109930 / -70.4453728, Professional -22.5109888 /
-70.4453590 (before -22.51326 / -70.44866). The rest is the return
tolerance: after one step the Professional stops at f = -8.4e-7 (|f| <
`EPS_F` 1e-6), the GNU at f = 1.9e-9. Tests `diprisco_plain_pro1` /
`diprisco_plain_pro2` (tolerance 5e-5).

## Pending

- Hardcoded `MAX_LADE_DIR_PASS` 50 and `EPS_LADE_DIR` 1e-13 (`stress.cc`).
- The viscoplastic and multi-surface returns keep the trial stiffness of
  the trial stress (no Professional evidence with Lade).
