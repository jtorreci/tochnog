# ISA: intergranular strain anisotropy extension for hypoplasticity

Objective: implement the ISA extension (`group_materi_plasti_hypo_strain_isa`, `materi_strain_isa_c`, `materi_strain_isa_eacc`)
in the GNU hypoplastic kernel, so it is computed instead of silently ignored (T13 class B triage, item K14).
Branch `dev/user-manual`. Delivery: ask-on-risk, work-unit commits. Runner: `scripts/build_safe.sh` (suite), focused probes
against the Professional 02-08-2026 binary.

## Specs

- S1 (L1) "me gustaría saber cuánto se prevé que costaría implementar ISA". Estimate given: 3-4 sessions, 1000-1500
  changed lines; main risk = identifying the Professional formulation.
- S2 (L2) "encaremos ISA. Estamos cerca de la convergencia con divergencias pactadas, no vamos a dejar esta deuda sin
  intentarlo". ISA is computed in FE runs (hypo10 = Professional: target disx 9.84045e-08 +- 1e-10). The
  `incremental_driver` keeps its syntax-only exit: it has no hypoplastic dispatch (L7).
- S5 (L7, L8) "probamos publicada y decidimos luego", then "ISA-EACC-RATE: ahora tenemos la versión publicada, la
  mantenemos. Es una divergencia tipo D.": the eacc rate is the published one; ISA-EACC-RATE and ISA-REYIELD are
  class D.
- S3 (standing rule) "mejor como Pro, si no da divergencias o cosas sin sentido". Where the GNU result differs from the
  Professional, it is measured and either fixed or recorded in DIVERGENCES.
- S4 (assumption, from K14 measurements) No explicit option is silently ignored: any ISA combination that is not
  implemented (for example with a kernel other than von Wolffersdorff) stops with an error naming the record.

## Tasks

| ID | S# | route | status | commit |
|---|---|---|---|---|
| T1 | S2, S3 | inline | done: numgeo theory manual (papers paywalled, no reference code used); parameters mapped by Pro probes | ff08b5c |
| T2 | S2, S4, S5 | inline | done: hypo.c kernel, plumbing, errors; RED on the base binary (targets fail, error inputs rc 0), GREEN | ff08b5c |
| T3 | S2, S3 | inline | done: 7 monotonic + cyclic probes vs Pro; tests group_materi_plasti_hypo_strain_isa1/2/3, _error1/2; hypo10 target needs the Pro eacc factor (ISA-EACC-RATE); re-yield residual ISA-REYIELD open | ff08b5c |
| T4 | S2, S3 | inline | done: user/dev pages, READMEs, incremental_driver_isa_parse_only, DIVERGENCES (B 27, total 226), SEGUIMIENTO, logbook L77 | ff08b5c |

## Log

- L1 2026-11-30 (owner): "me gustaría saber cuánto se prevé que costaría implementar ISA".
- L2 2026-11-30 (owner): "encaremos ISA. Estamos cerca de la convergencia con divergencias pactadas, no vamos a dejar
  esta deuda sin intentarlo".
- L3 2026-11-30 K14 evidence: hypo10 (Pro test, consent given, scratch k14) is one step dt 1, vely -1e-5 on the top of
  an axisymmetric unit quad4 under sigma 166.667, von Wolffersdorff 33/862600/0.32/1.09/0.67/1.21/0.21/1.5, IGS
  R 1.4e-4 mR 5 mT 2 beta_r 0.2 chi 7 theta 6, ISA "20.0 (chi_max) 0.017 (Ca)"; initial epi -8.0829e-5 (isotropic),
  episa_c -4.04145e-5, eacc 0. Comment: "Results are consistent with special purpose program of William Fuentes".
  Pro: disx 9.84045e-8, sigyy -167.743, episa_eacc 7.949e-3. GNU (ISA ignored): disx -3.963e-9, sigyy -167.168.
- L4 2026-11-30 T1 formulation. Open sources: Fuentes & Triantafyllidis 2015 (IJNAMG 39:1235), Poblete et al. 2016
  (Acta Geotech 11:1263), Fuentes et al. 2020 (Acta Geotech 15:1513) are paywalled (Springer login redirect, Zenodo
  copy deleted); the complete equation set is in the numgeo theory manual (j-machacek.github.io/numgeo, Hypoplasticity
  + ISA): h rate = eps rate - lambda_H N on F_H = ||h - c|| - R/2 = 0, N = (h-c)/||h-c||, lambda_H = <N:eps>/(1 + N:cbar),
  c rate = lambda_H cbar, cbar = b_h (c_b - c)/R, c_b = R/2 eps/||eps||; M = m (L + rho^chi N_hyp N) on F_H = 0,
  m_R L inside; m = m_R + (1 - m_R) y_h, y_h = rho^chi <N:eps>/||eps||, rho = 1 - ||R N - h||/(2R);
  eacc rate = Ca/R (1 - y_h - eacc) ||eps||, chi = chi_0 + eacc (chi_max - chi_0). Cyclic mobility (Z, c_z) not in
  the Pro record (2 values only) -> not implemented.
- L5 2026-11-30 T1 Pro probes (scratch isa/, own variants of hypo10): theta and mT have no effect with ISA; chi_max
  changes eacc slightly; Ca x2 -> eacc x1.99; R scaled with the state -> eacc ~ 1/R; R 2.8e-4 with the hypo10 state ->
  elastic (eacc 0, h = h0 + eps). Pro hyhis7 = rho (0.969113, kinematic model 0.969104). A pure strain-driven
  model of h, c (b_h = beta_r of the intergranular record, chi_0 = chi) reproduces Pro h, c to 3e-5. eacc: Pro =
  about 10x the formula (fitted factor 9.84-9.97 over 5 probes; y_h = 0 would still need 6.3-6.7), consistent with the
  eacc increment being accumulated in each of the 10 midpoint iterations of the intergranular loop (hypothesis,
  not proven). Decision pending: follow the Pro factor or the published formula.
- L6 2026-11-30 T2 kernel (uncommitted, env knobs TN_ISA_* still in hypo.c for calibration): hypo.c
  hypo_isa_increment / hypo_isa_substep, sigma_ ISA stiffness, hypoplas.cc reads/writes c and eacc in the
  integration-point unknowns, materi.cc assembles them, dof flags isac_indx / isaeacc_indx (input.cc, initia.cc,
  tochnog.h), elem.cc element-dof slots, general.cc dof class, error for ISA without von Wolffersdorff or without the
  ISA dofs. Pro scheme found by probes: ISA state integrated over the whole time step (fine sub-increments of 1e-3 R),
  stiffness from the END state, stress in 2 substeps (TN_ISA_WHOLE=1 TN_ISA_NSUB=2). With the eacc factor 10: 7
  monotonic probes eptxx within 0.1 % (dy1 2e-6, R2 elastic exact), sigyy <= 6e-6, h c <= 4e-4, rho <= 7e-5, eacc <=
  1.7 %; hypo10 target passes (post-point disx 9.8434e-8 vs 9.84045e-8 +- 1e-10). Cyclic probe (cyc: +-6e-5 vertical,
  dt 0.25): loading and unloading = Pro (sigyy 1e-5, eacc 0.3 %); at the re-yield after a reversal the Pro shows more
  plastic ISA flow (eacc +4.5e-3 vs +6e-5, c_yy moves +4.8e-8 against the published c rate, sigyy 0.13 %). Treating the
  whole re-yield step as plastic reproduces the Pro eacc (5.460e-2 vs 5.443e-2) but not h and c: cause open.
- L7 2026-11-30 (owner, on the eacc rate): "probamos publicada y decidimos luego". Final scheme without knobs:
  whole-step ISA, end-state stiffness, two stress substeps, published eacc. Probes vs Pro: sigyy <= 4e-5, eptxx
  -0.003 % (dy1) to -0.73 % (R 0.7e-4), elastic case exact; cycle: unloading sigyy 6.6e-4 off (eacc-driven chi).
  incremental_driver: no hypoplastic dispatch (only Mohr-Coulomb), the syntax-only exit stays (S2 rewritten).
  RED: base binary fails isa1/2/3 targets and runs the error inputs with rc 0. Suite 1603 OK, runs 226/226 (the two
  error tests then lacked the EXPECTED_ERROR marker, added and checked). Commit ff08b5c.
- L8 2026-11-30 (owner): "ISA-EACC-RATE: ahora tenemos la versión publicada, la mantenemos. Es una divergencia tipo D.
  ISA-REYIELD: seguramente al acumular más rápido eacc puede ser que también el flujo plástico se acumule. En todo caso
  convergemos prácticamente a valores de Pro. La velocidad es secundaria, y creo que nosotros somos más fieles a la
  teoría. ¿seguimos con K14?" Both rows moved to class D (B 25, D 87). Evidence note: the re-yield residual was
  measured with the Professional eacc factor (L6), so the eacc rate alone does not explain it.
