# c157-hardsoil

Objective: converge the hardening-soil law (`group_materi_plasti_hardsoil`) with the Professional 02-08-2026 (BACKLOG C157) and measure what it changes.
Branch: fix/c157-hardsoil (from dev/solver-interface). Delivery: ask-on-risk. Test runner: `scripts/build_safe.sh --clean` + local A/B of the hardsoil inputs (minipc, at most 4 jobs).

## Specs

- S1 "vamos a investigar C157".
- S2 "Pro es entonces mejor que GNU? materi_plasti_kappa sobra realmente? ¿vemos qué cambia al meter C157? lo podemos correr aparte en el minipc mientras en el omen sigue la suite"
  - Assumption: apply the five measured Professional behaviours on a separate branch, then measure the change (suite, hardsoil inputs old vs new vs Professional) before committing.

## Tasks

- T1 S1 inline — done: Professional probes (scratch c157b) found five causes, see L3.
- T2 S2 inline — done (b75e530): plasti.cc, stress.cc, check.cc, database.cc, tests renamed -sph -> -hshis; suite 1740 OK / 0 FALLO, audit 0; A/B see L4.
- T3 S2 inline — done (b75e530): 4 tests retargeted to Professional values, 3 new tests (RED on the base), user/dev docs, BACKLOG, DIVERGENCES (B row closed, class D HARDSOIL-SWITCH-ROUNDOFF), SEGUIMIENTO.

## Log

- L1 (2026-12-08) "vamos a investigar C157. Analiza bien el backlog por si quedan aún menos cosas, o por si no hemos metido alguna que haya quedado pendiente"
- L2 (2026-12-08) "Pro es entonces mejor que GNU? materi_plasti_kappa sobra realmente? ¿vemos qué cambia al meter C157? lo podemos correr aparte en el minipc mientras en el omen sigue la suite"
- L3 Professional measurements (relaxation of one quad4, initial sigxx -4 / -20 / -40, Eur 3000 / 1500, psi 0 / 0.2, initial epph by node_dof):
  - (1) gamma_p = |eps1 - eps2 - eps3| over the principal values of the hardsoil plastic strain epph (geotechnical sign, eps1 the most compressive), frozen at the step start: 8 initial-epph probes, implied gamma_p exact; initial kap or epp have no effect. The Professional does not require materi_plasti_kappa.
  - (2) Flow purely deviatoric, psi ignored.
  - (3) A trial beyond the asymptote (q >= qa) is returned; the GNU stayed elastic (f = DBL_MAX/1e6).
  - (4) The GNU E50/Eur switch took Eur on round-off at constant |p| (step 8 of 10 in isochoric loading). The Professional has the same defect at dt 0.001 (elastic loading -88.47 instead of -92.31): class D candidate.
  - (5) History dof name: Professional hshis, GNU sph.
  - Probe build results: relaxation = Professional to about 1e-4 relative. pro_other/hardsoil1 node 1 sigyy -368.81 (Professional -369.01, target -375.432 +- 10; current GNU -1812.4 once given materi_plasti_kappa and -sph). Isochoric loading converges with dt (kap 0.00267 / 0.00205 / 0.00202 at dt 0.1 / 0.01 / 0.001; Professional 0.00257 / 0.00229 / 0.00504).
- L4 (2026-12-08) Suite before retargeting: 4 failures (mhardsoil_plast, mhardsoil_gp0_off, hardsoil_kappa_iterations1/2), each = Professional on the converted input (oracle scratch c157c). A/B old vs new on all 17 hardsoil inputs (scratch c157ab): elastic / unloading tests identical except the dof name; gp0, elasti_k0_hardsoil1, linear_calculation_apply2, gammap_initial_index1 identical; relaxation tests change to the Professional values; Professional hardsoil1 node 1 sigyy -1812.4 -> -368.81 (Professional -369.01). Final suite 1740 OK / 0 FALLO, audit 0.
- L5 (2026-12-08) "pasamos el verificador independiente en materi_plasti_hardsoil_history y esperamos a la ronda 5 del omen para análisis y hacer push. ¿Cómo va la ronda 5?"
- L6 Independent verifier (scratch c157v.M1uF): rename sph -> hshis PASS (names registered from the basename only; materi_stress_pressure_history keeps sph byte-identical); BLOCKER gamma_p of small plastic strain: matrix_eigenvalues zeroes its cubic invariant below an absolute 1e-10 (math.cc EPS_Q), gamma_p 13-18 % low for |epph| <= 6e-4 (axial -0.0005: GNU sigxx -15.0715, Professional -15.188). Correction: plasti.cc scales epph by its largest entry before the eigenvalues; new test hardsoil_gammap_epph_small1 (RED -15.0715, GREEN -15.1878). Recheck of the verifier cases: ax1 / pl1 -17.0183, ax4 / pl4 -15.1878 (Professional -17.018 / -15.188). Advisories: both history initias share sph_indx, the first-declared dof stays 0 (pre-existing, documented, check.cc error pending); stale sph docs and the audit script mapping fixed. Suite 1741 OK / 0 FALLO, audit 0.
