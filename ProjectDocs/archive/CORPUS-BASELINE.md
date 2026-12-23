# GNU + Professional regression corpus — DEFINITIVE baseline (2026-08-30)

Superseded by [VERIFICATION.md](../VERIFICATION.md) and [convergence-report.pdf](../report/convergence-report.pdf); kept as a historical record.

Using F. Lorenzo's binary (Sources.zip jan-2014, built with
our pure-C hypo.c + lapack/blas from numlib-runtime) as the
reference, against HIS corpus of 197 tests:

## Regression verdict (the guarantee that we did not break what worked)

| binary | PASS |
|---|---|
| Fernando (reference) | 163/197 |
| Ours | 160/197 |

- **Real regressions: 2 of 163 (98.8% preserved)** (corrected
  verification — the first pass had a bug with rg -w and underscores):
  - force5 (phreatic level in FORCE_ELEMENT_EDGE_WATER — gap)
  - taylor3 (kap 2.564 vs 2.584, 0.8% above the 1% tolerance —
    marginal numerical difference, not a crash)
- **4 false regressions**: examp1, examp2, incnav5, matrix1 = the
  HONEST solver (fix A+B): the old criteria fake-passed with x=0
- beam2d family: fails in BOTH binaries (NOT our regression —
  the 2014 mesh-refine path was already broken in the original GNU)
- **1 improvement**: ho_othr2 (fails with Fernando, passes with ours)

## Complete GNU 2014: 160/197 (81%)

Failing families (the same as in the 2001):
- mesh-refine/generated-mesh (beam2d_1/2, refine4, tet10...): solve to 0
- honest Bi-CG (examp1/2, matrix1, incnav5, refine5)
- petsc1 (requires PETSC), ho_mech4 (materi_strain_plasti init)
- various feature gaps

## Professional 363: 69 PASS (19%) + post_element_force + quad6/interface (fa1840b)

253 parse errors = exact keyword backlog (missing_keywords.txt):
print_apply x29, inertia_apply x14, -total_pressure x11,
-matrix_pardiso x11, group_truss_elasti_young x9, ...

## Reproduction

- Fernando binary: /tmp/opencode/tn2014/build/tochnog (makefile
  adjusted: -m486 removed, -static removed, libgfortran+lapack from
  numlib-runtime, hypo.c from our GNU)
- Corpus: /tmp/opencode/tn2014/test/*.dat
- Logs: /tmp/t14_*.log (ours) /tmp/f14_*.log (Fernando)
