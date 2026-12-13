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

## Pending

- The di Prisco plastic residual on diprisc1 (about 0.08 %) is not caused
  by the Lade scheme or by the timing of the di Prisco history update:
  evaluating the yield function with the updated rc / chi / beta moves
  the result by less than 0.01 (the gap is about 0.022).
