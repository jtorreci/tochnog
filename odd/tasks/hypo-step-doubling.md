# Hypoplastic substepping: the Professional step-doubling scheme on every hypo route

Objective: integrate every hypoplastic route as the Professional 02-08-2026 does: step-doubling error control (tol 1e-3)
plus a per-step void ratio. This replaces the GNU 2 % increment halving. A second-order variant is studied afterwards.
Branch `feat/hypo-step-doubling`. Delivery: ask-on-risk, work-unit commits. Runner: `scripts/build_safe.sh` (suite),
focused probes against the Professional 02-08-2026 binary (`test/other/hypo1`-`13`).

## Specs

- S1 (L1) "si, adelante con todas las rutas hypo". Every hypoplastic route uses the Professional scheme:
  - the routes are von Wolffersdorff, lowangles / clay, Niemunis visco, intergranular strain, ISA and Masin;
  - each route is verified against its Professional `other/hypoN` test, or a dedicated probe when there is none;
  - a route whose Professional scheme turns out to differ is measured and recorded, not forced.
- S2 (L1) The scheme, as identified in BACKLOG C115 "Professional scheme identified":
  - **Error control:** try h (the whole step first); compare one Euler step h with two Euler steps h/2; accept the
    two-step result when ||s2 - s1|| <= 1e-3 ||s2||, otherwise halve h; no regrowth.
  - **History:** the stored substep (hyhis1) is h.
  - **Void ratio:** e = e0 + (1 + e0) eps_vol(step), computed once per step from the whole increment; it is used in
    every substep and stored.
  - `materi_plasti_hypo_substepping -no` keeps one Euler step (already equal to the Professional).
- S3 (L1) "Pero este es el primer paso. Cuando lo tengamos vamos a probar a montar un método de orden 2 sin costo extra
  y medimos contra lo que hayamos implementado". After S1, a second-order variant (Richardson: 2 s2 - s1, no extra
  evaluations) is built and measured against the S1 scheme. It is a study, not a default change (assumption).
- S4 (standing rule) Docs, SEGUIMIENTO, DIVERGENCES and BACKLOG are updated with each delivery. Changed suite targets
  are re-pinned to Professional values where a Professional run exists.
- S5 (2026-12-13) Owner: "si, me parece bien" to: "¿Lo implemento como registro opcional, solo para von Wolffersdorff
  y Masin, con la parte intergranular marcada como experimental hasta resolver el piso de error?".
  - An opt-in record (suggested `materi_plasti_hypo_substepping_order -second`) enables the three T5 pieces together:
    Richardson 2 s2 - s1, the exact per-substep void ratio, and the mid-step intergranular state.
  - Applies to the von Wolffersdorff and Masin routes. The intergranular part is documented as experimental.
  - The default is unchanged (= Professional). It is a GNU extension (class C).

## Tasks

| ID | Specs | Route | Status | Evidence |
|---|---|---|---|---|
| T1 | S1 S2 S4 | inline | done | `hypo.c` step doubling + per-step void ratio + hyhis2 midpoint over h; RED rc=1 / GREEN `hypo_step_doubling1`; suite 1860 OK, audit 0; `2a370e4` |
| T2 | S1 S2 S4 | delegated (mapping: disassembly of the Professional) | done | `hypo_igs_step()`; RED rc=1 / GREEN `hypo_step_doubling_igs1`; hypo2-4 5e-9; suite 1861 OK, audit 0; `a8ffab6` |
| T3 | S1 S2 S4 | delegated (mapping: disassembly) | done | acceptance (0.002 dtime, 1e-9) + ISA scheme, eacc published rate; RED/GREEN `hypo_step_doubling_accept1`; suite 1862 OK, audit 0; `55bab38` |
| T4 | S1 S2 S4 | delegated (mapping: disassembly) | done | Masin basic/clay/visco through `hypo_`; RED/GREEN 6 tests; suite 1868 OK, audit 0; `f76f78b` |
| T5 | S3 | delegated (study, context backstop) | done (study) | report in Log L11; scratch t5 |
| T6 | S5 S4 | delegated (writer: context backstop) | done | `materi_plasti_hypo_substepping_order -first/-second`; default bit-identical (hypo1/3/7/12 cmp); RED rc=1 / GREEN 4 tests; suite 1872 OK, audit 0; `c7d4621` |
| T7 | S5 | inline | done eb3f65c (suite 1872 OK, audit 0) | guard: no Richardson extrapolation into tension |
| T8 | S5 | delegated | done ab674a4 (suite 1873 OK, audit 0) | intergranular floor of `-second` = explicit Euler in `hypo_igs_step`; Heun sub-increments under `-second`; RED rc=1 / GREEN `hypo_substepping_second_igs1`; hypo3 order 2.04 |
| T9 | S1 S2 | delegated | done befab08 (suite 1874 OK, audit 0) | ISA `-no`: one stress substep (was two of dtime/2); RED rc=1 / GREEN `hypo_step_doubling_isa_no1`; hypo10 `-no` 1.2e-10, isa3 `-no` 1.8e-7 (near-isotropic cos3theta threshold: owner decision) |
| T10 | S1 S2 | delegated | done 1a1f47d (suite 1875 OK, audit 0) | clay + structure through `hypo_` (s first per substep, m_R plain lambda*, OCR with s); RED rc=1 / GREEN `hypo_step_doubling_masin_structure1`; hypo12+structure 8.0e-13; `visco_jm` unknown to the Professional (class C), unchanged |
| T11 | S1 S2 | inline | done 7f39b43 (suite 1875 OK, audit 0) | near-isotropic cos3theta threshold 1e-10 -> 1e-9 = Professional; RED rc=1 / GREEN `hypo_step_doubling_isa_no2`; isa3 `-no` 1.8e-7 -> 7.6e-10; no suite target moved |

Route note: inline. One understood change per task, no parallel units, so no writer trigger.

## Log

- L1 (2026-12-13) "si, adelante con todas las rutas hypo. Pero este es el primer paso. Cuando lo tengamos vamos a
  probar a montar un método de orden 2 sin costo extra y medimos contra lo que hayamos implementado"
- L2 (2026-12-13) Earlier evidence: BACKLOG C115 (`bb9f1e4`). Probe binaries in scratch c115v (`tn_probe7`:
  `TN_HYPO_SD`, `TN_HYPO_EMODE=4`).
  - The probe skipped `iuseepi`. On other/hypo2-4 and 6-10 it changed nothing, so those routes are untested.
  - other/hypo11-13 use `print_apply -no`, so they need a print record for a comparison.
- L3 (2026-12-13) Measured accuracy, from the convergence study (hypo1 with 30 iterations, dt refinement):
  - The Professional scheme is order 1.03, the GNU 2 % scheme order 0.83. The Professional error is half of GNU's at
    small dt.
  - The per-step void ratio costs almost nothing (sd0 ~ Professional).
- L4 (2026-12-13) T1 done.
  - The implementation is generic: every `hypo_()` route uses it.
  - Professional `other/hypoN`, relative node_dof difference:
    | test | before | after |
    |---|---|---|
    | hypo1 | 7.8e-4 | 2.5e-8 |
    | hypo6 | 4.6e-5 | 2.4e-13 |
    | hypo2 | 9.4e-3 | 4.1e-3 |
    | hypo4 | 3.0e-4 | 4.1e-4 |
    | hypo3 | 0.37 | 0.37 |
    | hypo10 | unchanged | unchanged |
  - Masin is unchanged (own kernels).
  - hyhis2 uses the midpoint over h. hypo_wolff_history_slots2 hyhis2 still 9.3e-3 off; the rho clamp is not the
    intergranular cause.
  - The exact void ratio (`void_ratio_linear -no`) has a 1e-5 residual.
  - Guard `hypo_wolff_igs_oedometer1` tolerance 0.002 -> 0.0025 (GNU -0.10256) until T2.
  - Next: T2.
- L5 (2026-12-13) Owner on the K14b guards: "1 con previsión de luego ir a fase 2, como habíamos hablado"
  (retarget to the Professional, then the second-order phase T5).
- L6 (2026-12-13) T2 done.
  - The intergranular strain is integrated once per step (scheme decoded from the Professional binary).
  - `hypo_wolff_igs_oedometer1` and test-2014 `hypo3` now pin -0.162914620443 (= Professional). oedometer2 keeps
    -0.10466.
  - Found for T3: the Professional acceptance rejects only when |s2| > 1e-9 and accepts every substep below
    0.002 dtime (GNU: 0.1 floor, 2e-6 dtime).
- L7 (2026-12-13) Owner on ISA: "Tasa publicada" (keep 1 eacc update; the Professional does 10).
- L8 (2026-12-13) T3 done.
  - Acceptance = Professional `hypo_law`: probe full reversal 2.2 -> 1e-8.
  - ISA is integrated once per step with the Professional scheme. With 10 updates hypo10 = Professional to 1e-10;
    with 1 update (default) it is at 1.3e-5.
  - isa1/isa3 retargeted to the new GNU values; the draft test `hypo_step_doubling_isa1` (Professional targets) was
    dropped.
  - Not decoded: the `-no` ISA path (1.5e-4) and the error / NaN fallbacks.
  - Other routes (ground11 0.19-0.30) are unrelated to the substepping.
  - Next: T4 Masin.
- L9 (2026-12-13) Owner on MASIN-IGS-STEP: "¿vuelve el pro a no ser estable y ganamos si hacemos una clase D como
  antes?"
  - Answer: the Professional is not unstable, only first order in dt (frozen end-of-step intergranular stiffness).
  - Owner: "Igual que K14b (Recomendado)".
- L10 (2026-12-13) T4 done.
  - The Masin laws are integrated through `hypo_` like the Professional: hypo7/8/9/12/13 match to 1e-12, also with
    `-no`.
  - Rows HYPO-SUBSTEPPING-MASIN, C22-HYPO12-DT, MASIN-IGS-STEP and HYHIS1-SUBSTEP were closed.
  - Not routed: visco_jm, clay structure, clay visco + clay intergranular.
  - Next: T5, the second-order study.
- L11 (2026-12-13) T5 study. Owner: "si, midamos la mejora (o en precsión o en velocidad)".
  - Richardson alone (2 s2 - s1) stays first order: hypo1 error 8.4e-5 -> 3.9e-5. The step-level frozen states
    dominate: the per-step void ratio and the once-per-step intergranular state.
  - Richardson plus the exact per-substep void ratio gives order 2.0-2.3 (hypo1, hypo7).
  - Adding the mid-step intergranular state cuts hypo3/hypo12 errors 9-25x, but the order stays below 2.
  - CPU at equal error: hypo1 8.2x, hypo7 4.6x, hypo12 10x, hypo3 7.4x less. The gain comes from fewer global
    steps; the equilibrium iterations dominate the CPU, so a looser tolerance does not help.
  - Robustness: about 570 runs, all rc=0, no non-compressive or NaN states.
  - Recommendation: an opt-in record (not the default, since it diverges from the Professional).
- L12 (2026-12-13) T6 done.
  - `-second` reproduces the T5 probe exactly.
  - Test `hypo_substepping_second1` uses N=128: at N=64 sigyy alone does not separate the schemes, so the test also
    pins sigzz and hyhis0.
  - Pending: no guard on a non-compressive extrapolated stress; the intergranular part is experimental; ISA and `-no`
    are not covered.
- L13 (2026-12-13) Owner: "pushea. ¿Vamos con lo que queda abierto?"
  - Branch pushed to origin. Open items are T7-T10.
- L14 (2026-12-13) T8 done. Cause of the intergranular floor of `-second`: the explicit Euler sub-increments of
  `hypo_igs_step` (candidate a). nsub doubles until a sub-increment moves h by 1e-3 |h|, so the sub-increment is about
  1e-3 R whatever the step and its Euler error is a step-independent, power-of-2-jittered floor.
  - Measured with a probe binary (env knobs), references self-converged (hypo3 6144 steps vs 3072: 1.7e-8; hypo12
    16000 vs 8000: 4.4e-7). Relative stress error, `-second` Euler -> Heun:
    hypo3 N 96/192/384/768/1536: 1.36e-3/1.07e-3/6.94e-4/4.56e-4/2.96e-4 (order 0.62) -> 2.05e-4/1.66e-4/4.05e-5/
    9.86e-6/2.40e-6 (order 2.04); hypo12 N 1000/2000/4000: 4.09e-5/3.11e-5/2.25e-5 -> 2.09e-5/2.83e-6/8.78e-7.
  - Ruled out: Euler tolerance 1e-5 (lower floor, order 0.8-1.5); the end-state direction (no change on hypo3, worse
    on hypo12); the current p in Masin clay m_R (candidate c: bit-identical on hypo12); the 1e-6 s reversal ramp of
    hypo3 (narrowed: same errors). Candidate b (switch / rho clamp) is not limiting: Heun alone gives order 2.
  - Limit: hypo12 reaches order 2 only once the strain step is below about R (N >= 1000); at N 250-500 the Euler
    errors were smaller by cancellation. The intergranular part is no longer marked experimental.
  - `-first` passes heun 0: probe-vs-new `.dbs` identical on hypo3 / hypo12 default runs.
- L15 (2026-12-13) T9 done (`befab08`). Cause of the ISA `-no` gap: `hypo_` took two stress substeps of dtime/2 for
  ISA without step doubling; the Professional takes one of the whole step (its `hyhis1` = dtime, `hyhis2` of an
  isotropic start). The eacc rule already matched (one update with `-no` in both).
  - Relative difference to the Professional with `-no` (sigyy / eacc), before -> after: hypo10 (= isa1)
    8.2e-6 / 1.1e-3 -> 1.2e-10 / 1.1e-8; isa2 1.6e-5 -> 2.6e-10; isa3 (cycle) 1.5e-4 -> 1.8e-7.
  - isa3 residual: appears in the one step starting almost isotropic (tr(dev(T/trT)^2) 2.6e-10). `sigma_` sets
    cos3theta = 1 below 1e-10; the Professional below 1e-9 (one-step probes bracket it between 9.8e-10 and 1.07e-9).
    With 1e-9 isa3 `-no` reaches 7.6e-10. Shared by every von Wolffersdorff route, default included: not changed,
    owner decision needed (DIVERGENCES class B HYPO-COS3-ISOTROPIC).
  - Under `-no` `hyhis2` / `hyhis6` differ on every route (hypo1, hypo3, hypo10 with `-no`), stresses equal to 3e-8:
    class B HYPO-NO-HYHIS, not decoded.
  - Sigma error flags: no probe raised one, so the Professional "ignore errors under `-no`" rule stays untested and
    unimplemented.
  - Default ISA and the other routes byte-identical (other/hypo1/3/7/9/10/12, isa1/isa3, igs_no1, masin_no1,
    hypo1/hypo3 `-no`). Scratch `/tmp/claude-1000/s/166633996687/scratchpad/t9.DoEi`.
- L16 (2026-12-13) T10 done (`1a1f47d`).
  - `visco_jm` (`group_materi_plasti_hypo_masin_clay_visco_jm`, Jerman-Masin) is not a Professional record: the
    02-08-2026 binary has no such string and stops with "I do not know : group_materi_plasti_hypo_masin_clay_visco_jm".
    Kernel kept (probe `.dbs` identical before/after); DIVERGENCES class C MASIN-CLAY-VISCO-JM. No test with
    Professional targets is possible, so `hypo_step_doubling_visco_jm1` was not created.
  - Clay + structure: probes from `other/hypo12` with its structure record (k 0.4, A 0.1, s_f 1.5, s0 2), 100 steps.
    Professional scheme found by probing: s updated first in every substep as the basic law (no-intergranular
    variants equal to 1e-12 with that alone); with the intergranular strain m_R uses lambda*, not lambda*/Stf
    (candidates ruled out: no structure in the rate 1.2e-1; step-start s in the rate or in m_R 3.4e-3). `hyhis5`
    (OCR) includes the factor s (Professional 4.767 = 2.401 x s).
  - Relative stress difference to the Professional, before -> after: with clay intergranular strain 5.3e-3 ->
    8.0e-13; without 2.2e-4 -> 2.9e-12; clay visco + structure 8.6e-2 -> 1.8e-12; `-no` 4.8e-4 -> 3.9e-12; `-no` with
    intergranular strain 3.7e-1 -> 3.7e-12; every hyhis slot to 3e-12.
  - Other routes byte-identical (other/hypo1/3/7/8/9/10/12/13, `visco_jm` probe; `.dbs` differ only in
    `time_calculation`). No suite target retargeted. Scratch `/tmp/claude-1000/s/166633996687/scratchpad/t10.O2fX`.
- L17 (2026-12-13) Owner on the cos3theta threshold (T9 finding): "lo que me planteas es subir el umbral en el que se
  considera una cifra nula, ¿verdad? el umbral actual está por debajo de la convergencia, así que subirlo no debería
  cambiar (por cambiar el umbral). Si mejora la convergencia y no perjudica nuestro criterio, adelante"
  - T11 done inline: `sigma_` threshold 1e-9. Full suite 1875 OK / 0 FALLO with no retarget (no other target moved),
    audit 0. isa3 with `-no` vs Professional: sigyy 1.8e-7 -> 7.6e-10, eacc 7e-9. hyhis2/hyhis6 still differ under
    `-no` (HYPO-NO-HYHIS, open). RED: probe build with 1e-10 fails `hypo_step_doubling_isa_no2` (rc=1); the
    Professional and the new build pass it. DIVERGENCES HYPO-COS3-ISOTROPIC removed, B 5, total 241.
