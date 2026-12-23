# Validation against Tochnog Professional — section-force baseline

Superseded by [VERIFICATION.md](../VERIFICATION.md) and [DIVERGENCES-PROFESSIONAL.md](../DIVERGENCES-PROFESSIONAL.md); kept as a historical record.

**Status**: BASELINE (2026-08-28) — repeatable harness built and baseline
tables documented. The solver fix (C/D batch in
`DIAG-SOLVE-MIXTO.md`) will be accepted with this harness.

**Related**: `ProjectDocs/DIAG-SOLVE-MIXTO.md` (§11: preliminary manual
verification of the Professional; §5.4: the 0.2315× fixed point of the
1-through-thickness quad4). Harness: `scripts/compare_professional.sh`.

---

## 1. Objective and method

Convert Tochnog Professional's OWN validation tests
(`test/other/force*.dat`, `beam2d_3.dat`, `tutorial_4.dat`) to GNU
syntax, run EVERY model with BOTH binaries, extract the section forces
(`node_dof_calcul` from the `.dbs`) and compare them against analytic
statics. This harness is the acceptance criterion for the mixed u-σ
solver fix (C/D batch).

Binaries:

| binary | path | notes |
|---|---|---|
| Tochnog Professional (reference) | `$TOCHNOG_PROF_BIN` (e.g. `/tmp/opencode/tn_prof/tochnog_version_02-08-2026/src/tochnog`) | static, 02-08-2026 build from the author's public Drive ("PublicDennis"); not version-controlled (56 MB) |
| Tochnog GNU (our build) | `build/tochnog` (link with `scripts/build_safe.sh`; requires `LD_LIBRARY_PATH=external-downloads/numlib-runtime`) | `documentation-improvement` branch, solver with honest criteria + CG (A+B fix, commit 268a0d8) |

The `scripts/compare_professional.sh` harness runs each model with both
binaries, extracts `node_dof_calcul` from the two `.dbs` files and emits
a Markdown table (see §8 for reproduction).

---

## 2. `node_dof_calcul` layout and conventions (both binaries)

The two binaries use the SAME layout (verified record by record
in the `.dbs`):

**2D (9 values)**:
`norx_sig nory_sig nors_sig shex_sig shey_sig shes_sig momx_sig momy_sig moms_sig`

**3D (16 values)**:
`norx_sig nory_sig norz_sig nors_sig shex_sig shey_sig shez_sig shes_sig
mom1x_sig mom1y_sig mom1z_sig mom1s_sig mom2x_sig mom2y_sig mom2z_sig mom2s_sig`

The directional components (`norx/nory`, `shex/shey`, `momx/momy`) are
the physical vector drawn in the thickness direction `t̂` (Professional
manual 6.913: "the components ... are only convenient values for
getting clear plots"; the vector magnitude = the physical value).

### `s` components (nor_sig, she_sig, mom_sig) — CONVERGED (sprint 12 batch 1)

The GNU now emits SIGNED scalars like the Professional
(`nors = −12.34` in compression; signed `moms`/`mom1s`/`mom2s`;
`shes` always positive — manual 6.913). It previously emitted `|value|`
(divergence documented below, history). Evidence of convergence:
force10 node 5, GNU `nory/nors/shey/shes/mom1y/mom1s =
−12.34/−12.34/−100/+100/−5000/−5000` = the Professional digit for
digit (see §13).

<details><summary>History (pre-sprint-12, obsolete)</summary>

| component | Professional | GNU (BEFORE) |
|---|---|---|
| `nors_sig` 2D | SIGNED COPY of the dominant component (e.g. `nors = nory = −12.34` in force7) | `|nor|` ALWAYS non-negative (the "design value") |
| `shes_sig` 2D | signed copy (`shes = shey = +100`) | `|she|` |
| `moms_sig` 2D | signed copy (`moms = momy = −5000`) | `|mom|` |
| `nors_sig` 3D | signed scalar (`−12.34`) | `|nor|` |

Empirically verified: force7q4 (Professional) node 2:
`0, −12.34, −12.34, 0, +100, +100, 0, −5000, −5000` — the `s` values
carry the component's sign. The GNU on the same model (pre-fix-C/D):
`0, +15.23, +15.26, 0, −271.2, +271.7, 0, +4974, +4981`. The Professional
manual (6.913) defines the `s` values as "the physical real size",
but emits them signed (its mom2s = −2.7e-13 in force10 is impossible
as a magnitude) — the signed scalar is the correct reading of its
behaviour.

</details>

### Directional components (sign) — CONVERGED (sprint 12 batch 1)

`t̂` = thickness direction: the GNU now uses `t̂ =
normalize(reference_point − centroid)` (pointing TOWARD the
reference_point) — the Professional orientation, MEASURED by moving
its reference_point in force10 (orig/refx/refdiag, §13). It previously
used the opposite orientation and EVERY directional component had an
inverted sign (identical magnitudes). The harness GNU/Prof ratios
changed from −1.0000 to +1.0000.

The GNU does not have the `-norx_sig`/`-nory_sig`/... `target_item`
labels (the `_sig` enums are not registered); GNU targets use
POSITIONAL INDEXING (`target_item <i> -node_dof_calcul <node> <pos>`
with pos 0..8 in 2D, 0..15 in 3D — see `gforce7.dat`).

---

## 3. Baseline by model (analytic statics | Professional | GNU | ratio)

### 3.1 force7 — 2D quad9 cantilever (2 elements, L=100, h=10)

Right-edge load `(fx,fy) = (−1.234,−10)`/unit length
→ total `(−12.34, −100)`. Statics: `N = −12.34`, `V = +100`,
`M(x) = −100·(100−x)` (`M(0) = −10000`, `M(50) = −5000`, `M(100) = 0`).
Section x=50 (node 7):

| qty | analytic | Professional (force7) | GNU (gforce7) | GNU/Prof ratio |
|---|---|---|---|---|
| N | −12.34 | −12.3399999999 | +15.2339 | 1.23× (magnitude) |
| V | +100 | +100.0000000000 | −271.25 | 2.71× |
| M | −5000 | −4999.99999999 | +4973.56 | 0.995× ✓ |

The GNU converges but with boundary pollution: `M(x=0) = −7920` (0.79× of
−10000), `M(x=100) = −2097` (analytic 0), `N` 1.23×, `V` 2.7×. The
integrated shear of the mixed formulation is contaminated (the documented
`[0.5P, 1.5P]` band was measured on 8-element meshes; with 2
elements it falls outside the band). The Professional is EXACT to 1e-10
on every section, including boundary sections.

### 3.2 force7 with 8 quad9 (gforce7_ref) — the healthy case

Same geometry, 8 elements of 12.5×10. The GNU converges and the
INTERIOR sections (x ≥ 25) are excellent:

| qty | section | analytic | GNU | ratio |
|---|---|---|---|---|
| N | x=50 (node 23) | 12.34 | 12.3382 | 1.0000 ✓ |
| M | x=50 | −5000 | −4986.7 | 0.9973 ✓ |
| M | x=75 | −2500 | −2485.3 | 0.9941 ✓ |
| V | x=50 | 100 | 147.0 | 1.47× (mixed band) |

Residual pollution in the boundary elements (the clamped-end
element: `M(x=0) = −1544` vs −10000; the loaded-tip
element: `M(x=100) = −146` vs 0) — the weak free-surface
condition of the mixed formulation (documented in
`manual-developer/post_calcul_materi_stress_force.md`). The Professional
on the SAME mesh type gives exact statics on every section.

### 3.3 force7q4 — 1-through-thickness quad4 cantilever (2 elements, L=100) — PATHOLOGICAL CASE

The EXACT model from the Professional test with quad4. Same statics as
force7.

| qty | analytic | Professional (force7q4) | GNU (gforce7q4) |
|---|---|---|---|
| N | −12.34 | −12.33999999989 EXACT | **SOLVER DIVERGES** (relative residual 9.4e7, 80 CG iterations) |
| V | +100 | +100.0000000000 EXACT | **DIVERGES** |
| M(x=50) | −5000 | −4999.999999991 EXACT | **DIVERGES** |

**New finding**: with the honest solver (A+B), the Professional's
2-element (50×10) quad4 cantilever **does not converge in the GNU** — CG
breaks down (the residual grows to 9.4e7). The 0.2315× fixed point documented
in DIAG §5.4 was measured on the L=8 cantilever (8 quad4 of 1×1), which DOES
converge; the 2-element L=100 model is a divergence case —
a new acceptance criterion for the C/D batch. With SuperLU (direct), the
model runs but gives ~0 (an artefact of the staggered scheme with the exact
solve — iteration 2 sees a RHS ≈ 0; same effect documented in
DIAG §5.4 "iterations 1: σ not yet updated").

### 3.4 force7q4 with 8 quad4 (gforce7q4_ref) — the 0.23× fixed point

Same physics, 8 elements of 12.5×10: the GNU CONVERGES and gives the
locked fixed point (same phenomenon as DIAG §5.4):

| qty | section x=50 | analytic | GNU | ratio |
|---|---|---|---|---|
| M | node 9 | −5000 | −1074.2 | **0.215×** (lock) |
| V | node 9 | 100 | 64.6 | 0.65× |
| N | node 9 | 12.34 | 12.32 | 1.00× ✓ |

### 3.5 ffq4 — 1-through-thickness quad4 fixed-fixed beam (10 elements, L=100)

Uniform load `p = 1`/unit on the top edge, both ends
fixed. Static identity: `|M_end| + |M_center| = pL²/8 = 1250`
(deep/Timoshenko beam for h/L = 0.1: ends ±825, centre ±425).

| qty | analytic | Professional (ffq4) | GNU (gffq4) | ratio |
|---|---|---|---|---|
| M_end (x=0) | −825 (deep) | −825.0000000036 | −148.1 | 0.180× |
| M_center (x=50) | +425 (deep) | +425.0000000068 | +98.5 | 0.232× |
| \|M_end\|+\|M_center\| | 1250 | 1250.0000000104 EXACT | 246.7 | **0.197×** |

The GNU violates the identity `|M_end|+|M_center| = pL²/8` by a factor
of ≈ 5 (0.197×); the DIAG road model (§8.1, same physics)
measures 0.143× — the locked range 0.14–0.20× depending on the mesh. The
Professional satisfies it EXACTLY to 1e-10 (the 825/425 values are for a
deep beam, not Euler 833/417 — shear deformation is
physical here).

### 3.6 force10 / force13 — 3D hex8 cantilever (2 elements 10×10×50)

Top-face load `(0, 10, −1.234)`/unit area → total
`(0, 1000, −123.4)`. Statics at z=50 per unit width:
`N = −12.34`, `V = −100`, `M = −5000` (Professional targets:
`nory_sig −12.34`, `shey_sig −100`, `mom1y_sig −5000`).

| qty | analytic | Professional (force10/13) | GNU (gforce10/13) |
|---|---|---|---|
| nory (z=50) | −12.34 | −12.3399999996 EXACT | **SOLVER DIVERGES** (residual 2.8e7 — documented 3D degeneration) |
| shey | −100 | −100.0000000000 | **DIVERGES** |
| mom1y | −5000 | −5000.000000000 | **DIVERGES** |

The Professional also gives ELEMENT section results
(`post_element_force_result`, which the GNU does not have): at z=0
`N = −123.4, V1 = 0, V2 = 1000, M1 = 0, M2 = −100000` EXACT; at z=50
`M2 = −50000`. The GNU cannot solve the LOADED 3D cantilever with hex8
(the degeneration of the 3D mixed solve is documented in
`manual-developer/post_calcul_materi_stress_force.md`; this is why GNU 3D
tests use prescribed deformation). With loaded hex27, the GNU
DOES solve (verified in the DIAG: `cant3d_hex27`: `mom ≈ 1.1·P·(L−x)`,
`she ≈ P`; hex8 ×8: `mom ≈ 0.26·P·L` — the 3D 1-through-thickness lock).

### 3.7 beam2d_3 (quad6) and tutorial_4 — NOT converted

- `beam2d_3.dat`: uses `-quad6` elements (not supported by the GNU) and
  `sigxx` targets at `post_point` (not section forces). It does
  not contribute to the node_dof_calcul comparison → discarded.
- `tutorial_4.dat`: uses `-materi_stress -force`, but on the sheet-pile
  group in a complete geotechnical simulation (MC plasticity,
  groundflow, excavations, time-dependent BCs) without clean section-statics
  targets → discarded (disproportionate effort,
  no baseline value).

---

## 4. Cross-validation of OUR MSF tests in the Professional

### 4.1 msf_shear (simple shear: she = G·γ·h = 0.384615)

Conversion to Professional syntax (`msf_shear.dat`): quad4 [0,1]²,
bottom edge fixed, top edge with prescribed `velx = 1e-3` (dt=1
→ γ = 1e-3).

| quantity | GNU (msf_shear, materi_stress_force.430) | Professional |
|---|---|---|
| σ_xy (field) | G·γ = 0.3846153846 (integrated she = 0.3846153846 EXACT) | σ_xy = 0.3846153846 EXACT (`.dbs` node_dof) |
| she (node_dof_calcul) | 0.3846153846 | 0 (Professional quirk: with pure Dirichlet loading, `-force` produces no values — see note) |

Note: the Professional's `node_dof_calcul` gives 0 in cases
prescribed by displacement WITHOUT applied loads (also verified
with the pure-shear loaded case on an elongated 4×1 quad4). Cross-validation
is done at field level: the Professional's σ_xy
in the EXACT msf_shear configuration = 0.3846153846 = the GNU she
to 12 decimal places. Our implementation of `she = |∫σ_nt ds|` is
correct.

### 4.2 msf_tunnel3d (hoop: nor = p·R = 0.1)

Full conversion to Professional syntax (`msf_tunnel3d.dat`): 144
nodes, 8 hex27, prescribed radial expansion `u_r = u0·r/R` (u0=1e-3),
ν=0, `direction_exclude (0,0,1)` (tunnel axis), reference point
(0,0,0.25). Statics: `nor = E·u0·t/R = 0.1` (= `p·R` with equivalent
pressure p = 0.1).

| quantity | GNU (msf_tunnel3d) | Professional | note |
|---|---|---|---|
| nors (hoop) | **0.10000000 EXACT** | 0.09980686 | 0.19% below (FE discretization of the curved ring) |
| shes | 0 EXACT | 0.013727 | the Professional carries a shear artefact of 13.7% of nor |
| mom1s / mom2s | 0 / 0 EXACT | −2.0e-4 / 0 | |

The GNU gives the EXACT analytic value (the prescribed field is linear and
the hex27 interpolates it exactly); the Professional gives the discretized
FE value. **Both converge to nor ≈ p·R = 0.1** — POSITIVE cross-validation
of our 3D section integration.

---

## 5. Executive baseline summary

- **The Professional is EXACT (1e-10) in ALL cases**, including
  the pathological ones (1-through-thickness quad4) and boundary sections. Its
  formulation/solve does not suffer from the GNU bug (DIAG §11.3).
- **The GNU with quad9 (healthy case)**: excellent interior sections
  (N 1.0000×, M 0.994–0.997× with 8 elements), with pollution in the
  boundary elements and contaminated mixed shear (1.3–2.7× depending on the
  mesh). It is not exact like the Professional, but MSF integration
  is correct (the error source is the mixed-solve σ field).
- **The GNU with 1-through-thickness quad4 (pathological case)**: measured
  locked fixed point 0.197× (gffq4) / 0.215× (gforce7q4 8-el) / 0.143×
  (DIAG road model) — the documented "0.23×" family; and
  the 2-element quad4 cantilever (the Professional's EXACT force7q4)
  also **DIVERGES** in the current GNU (CG breakdown) — a new finding.
- **The GNU with loaded 3D hex8**: DIVERGES (documented degeneration);
  the Professional is exact. Loaded hex27 does converge (DIAG).
- **Conventions**: identical 2D/3D layouts; the Professional's `s` values
  (2D) are signed copies of the components while the GNU always emits
  magnitudes; directional components carry the opposite sign
  because of the `t̂` orientation.

---

## 6. Acceptance criteria for the solver fix (C/D batch)

With this harness, the fix is accepted when:

1. `gforce7q4` (2 quad4, L=100) converges and gives N/V/M ≈ 1.000× (or at
   least the 0.23× fixed point with documented honest convergence).
2. `gforce10`/`gforce13` (loaded hex8) converge and give the Professional
   values (or fail with an honest message, never a silent residual).
3. `gforce7q4_ref` (8 quad4) and `gffq4` maintain/improve the fixed point
   towards 1.000× without breaking the suite (199 tests).
4. `gforce7_ref` (8 quad9) maintains interior N/M ≥ 0.99× and reduces
   boundary pollution (the clamped-end/tip elements).

---

## 7. Files

| file | content |
|---|---|
| `validation-suite/test-2014/gforce7.dat` | force7 → GNU (quad9 2-el) |
| `validation-suite/test-2014/gforce7q4.dat` | force7q4 → GNU (quad4 2-el, diverges) |
| `validation-suite/test-2014/gforce7q4_ref.dat` | A/B 8 quad4 (0.215× fixed point) |
| `validation-suite/test-2014/gforce7_ref.dat` | A/B 8 quad9 (healthy case) |
| `validation-suite/test-2014/gffq4.dat` | ffq4 → GNU (fixed-fixed, 0.197×) |
| `validation-suite/test-2014/gforce10.dat` / `gforce13.dat` | force10/13 → GNU (hex8, diverges) |
| `scripts/compare_professional.sh` | repeatable harness (version-controlled) |
| `ProjectDocs/archive/VALIDACION-PROFESIONAL.md` | this document (version-controlled) |

The suite `.dat` files are gitignored (like all tests); the
script and documentation are version-controlled.

---

## 8. Reproduction

```bash
# 1. Professional inputs (its own tests + previous conversions)
mkdir -p ~/tn_prof_inputs
cp <prof_dist>/test/other/force7.dat <prof_dist>/test/other/force10.dat \
   <prof_dist>/test/other/force13.dat ~/tn_prof_inputs/
# force7q4.dat, ffq4.dat, msf_shear.dat, msf_tunnel3d.dat: conversions
# documented in DIAG §11 and §4 of this document (regenerable)

# 2. harness (requires the Professional binary; the GNU is used from build/)
TOCHNOG_PROF_BIN=/path/to/tochnog_professional \
  scripts/compare_professional.sh          # all models
TOCHNOG_PROF_BIN=... scripts/compare_professional.sh gforce7 gffq4  # subset
```

The script runs each model in its own working directory
(`/tmp/opencode/compare_runs/<model>/{gnu,prof}`), extracts
`node_dof_calcul` from the `.dbs` files and compares against the analytic
targets, reporting honest-solver divergences when
they occur.

---

## 9. POST-FIX (2026-08-28) — results with the u-σ scheme C/D fix

**Status**: acceptance harness GREEN with fix D (element-consistent
feedback + consistent σ recovery, `DIAG-SOLVE-MIXTO.md`
§12). Re-run: `TOCHNOG_PROF_BIN=... scripts/compare_professional.sh`
(date 2026-08-28T13:57Z; ratios use the `s` components = magnitudes,
sign-convention-agnostic for `t̂`).

### 9.1 Summary by model (GNU POST-fix vs Professional)

| model | pre-fix | POST-fix | Professional | note |
|---|---|---|---|---|
| `gforce7q4` (2 quad4) | **DIVERGES** (CG breakdown) | **CONVERGES**; N 0.88×, V 0.10×, M 0.033× | EXACT (1e-10) | the divergence was a GNU input BC BUG (velx on bottom edge 1,2,3 instead of left edge 1,4 → rigid rotation mode → singular matrix; corrected). M 0.033× = the element's own locked solution on the 2-element mesh |
| `gforce10`/`gforce13` (hex8 3D) | **DIVERGES** | **CONVERGE**; **N = 12.34 EXACT (1.0000×)** | EXACT | BC BUG: `-ra 1 4` = list {1,4}, not range 1..4 → bottom face with only 2 corners → free rigid rotation; corrected to `1 2 3 4`. Hex8 axial statics are EXACT; section mom remains locked (element, documented) |
| `gforce7q4_ref` (8 quad4 plain) | 0.215× | **0.215× (byte-identical)** | EXACT | plain quad4 keeps its formulation solution (ELEMENT lock, SRI opt-in) |
| `gffq4` (10 quad4 plain) | 0.197× | **0.197× (byte-identical)** | 1250 EXACT | same |
| `gforce7` (2 quad9) | M 0.995× | **M 0.996× (unchanged)** | EXACT | N/V with the documented mixed pollution (1.24×/2.7×) |
| `gforce7_ref` (8 quad9) | N 1.0000×, M 0.997× | **N 1.0011×, M 0.9986×** | EXACT | healthy case without regression |
| `qsri_beam2d_sri` (8 quad4 SRI) | 0.2315× (locked fixed point) | **0.9375× = P·(L−0.5) EXACT** (fixed point stable at 32 iterations) | (not compared — own model) | **the scheme's fixed point now = the SRI element solution** (classic Hughes reference) |

### 9.2 Acceptance criteria (VALIDACION §6) — status

1. `gforce7q4` converges → **PASS** (honest convergence, documented
   element-formulation values).
2. `gforce10`/`gforce13` converge and give the Professional values →
   **PASS** (N exact; mom remains locked = hex8 element physics).
3. `gforce7q4_ref`/`gffq4` maintain/improve the fixed point without breaking
   the suite → **PASS** (byte-identical; SRI improves to 0.9375×).
4. `gforce7_ref` maintains interior N/M ≥ 0.99× → **PASS** (1.0011×/0.9986×).

### 9.3 Finding about the Professional element (requested investigation)

The Professional gives EXACT statics with 1-through-thickness quad4 (1e-10) using
`group_materi_membrane -yes` + `-total_linear` with 2×2 GAUSS integration points
(verified in its `force7q4_flavia.res`: `+-5.773502691900e-01`
= `+-1/√3`). Its nodal σ FIELD is equally polluted (σ_xy at the
clamped end = −90.9 vs beam τ(y=0) = 0; σ_xx ±48 vs ±600) —
but its section forces are exact → its `node_dof_calcul` does NOT come
from raw nodal σ (consistent with section statics based on
equilibrium/internal forces or a monolithic mixed solve with global σ).
I do NOT attempt to replicate its element (no source): the scheme fix makes
OUR formulation converge to ITS formulation solution (locked
plain, SRI at 0.9375×, quad9/hex8 at its value).

### 9.4 Suite

199/199 runs + file checks OK. Only one test updated:
`qsri_beam2d_sri` (the build_safe.sh check verifies the new fixed point's
0.9375× moment; the old 0.3125× was the 2-iteration transient).

---

## 10. POST-L4 (2026-08-28) — σ source = element integration points

**Status**: L4 of the materi_stress_force sub-sprint changed the section-stress
source from recovered NODAL values (`NODE_DOF`) to the element's
INTEGRATION POINTS (`ELEMENT_DOF`, the constitutive stresses
used by the element — "the element forces needed for
this option are setup in a timestep", manual 6.913). Re-run:
`TOCHNOG_PROF_BIN=... scripts/compare_professional.sh`
(2026-08-28T15:11Z; ratios on the `s` components = magnitudes).

### 10.1 Harness results (GNU POST-L4 vs Professional)

| model | pre-L4 | POST-L4 | Professional | note |
|---|---|---|---|---|
| `gforce7` (2 quad9) | N 1.2345×, V 2.7125×, M 0.9947× | **N 1.2365×, V 2.7167×, M 0.9976×** | EXACT | N/V pollution does NOT disappear: recovered nodal stresses are the EXACT mean of the IPs of adjacent elements (verified in the .dbs) → pollution lives in the σ FIELD (IPs = nodal); the MOMENT improves (0.9947 → 0.9976) |
| `gforce7q4` (2 quad4) | N 0.88×, V 0.10×, M 0.033× | N 0.88×, V 1.79×, M 0.0324× | EXACT | V changes because of the per-element shear average (|∫σ_nt| per face); the element's locked solution is intact |
| `gforce7q4_ref` (8 quad4) | 0.215× | **0.215× (byte-identical)** | EXACT | plain quad4 keeps its formulation solution |
| `gffq4` (10 quad4) | 0.197× | **0.197×** | 1250 EXACT | same |
| `gforce7_ref` (8 quad9) | N 1.0011×, M 0.9986× | **N 1.0011×, M 0.9986×/0.9970×, V 1.4719×** | EXACT | healthy case without regression |
| `gforce10`/`gforce13` (hex8 3D) | N 1.0000× | **N 1.0000× (12.34 EXACT)** | EXACT | through the documented FALLBACK: in 3D models solved with `derivatives`, the staggered loop does NOT propagate deformation to the element IPs (ELEMENT_DOF is zero) → the section reads recovered nodal stresses (single warning) |
| `msf_shear` | 0.3846153846 | **0.3846153846 EXACT** | σ_xy EXACT | simple shear, unchanged |
| `msf_tunnel3d` | 0.1 EXACT | **0.1 EXACT** | 0.09980686 | unchanged |

### 10.2 How σ is reconstructed on the section from the IPs (evidence-based decision)

- Section quadrature (Gauss(2)/Lobatto(3) according to npol) does NOT
  change. What changes is the SOURCE evaluated at the section
  points: LAGRANGE reconstruction of the element's IP field
  (the 1D weights of the element's OWN rule, replicated
  from pol(): Lobatto with nodes by default, Gauss for SRI quad4 and
  MINIMAL rules, 1 point on the axisymmetric axis).
- Rules with nodes (quad9/hex27 Lobatto, quad4/hex8 corners): the
  section points COINCIDE with the face IPs → the weights
  are the Kronecker delta (direct ELEMENT_DOF read).
- Interior rules (SRI quad4 2×2 Gauss): the weights interpolate/
  extrapolate the IP field to the section point (the same
  "same B" reconstruction as fix D-b; the SRI moment remains
  byte-identical — 0.9375·P·L — and shear now reads the raw σ_xy
  at the Gauss points, measured 8.4·P — Q4 σ_xy is not
  superconvergent, DIAG §12.4).
- The change does NOT achieve the Professional's exact statics: quad9
  N/V pollution lives in the σ FIELD (the IPs have it too) and the
  Professional is exact because it does NOT integrate the raw field (neither nodal nor
  IP) — consistent with a calculation using element internal forces/equilibrium.

### 10.3 Suite

201/201 runs + file checks OK (199 + msf_cant3d_hex27 +
msf_axisym). Checks updated WITH justification: quad9/hex27 averages
(midside-plane nodes use the OWN element's faces — correct per manual 6.906; FE band < 2e-3), pure-bending
shear (2.3e-4 = 2.3% of P, the order of the per-element |∫| average),
and qsri shears (2.07·P plain / 8.4·P SRI — the IP
source reads raw σ_xy).

### 10.4 L4 conclusion (what it closes and what it does NOT)

- **CLOSES**: (a) question (b) in DIAG §12 ("su estática NO viene
  del σ nodal crudo") — they do not come from IP σ either: nodal stress is the
  exact mean of the IPs, both polluted; the Professional integrates
  using internal forces/equilibrium (see papers/PAPER-LINES.md); (b)
  3D validation with REAL load (msf_cant3d_hex27: mom1 = P·(L−z)
  within 9%); (c) the axisymmetric case pending from L2 (msf_axisym:
  nor = σ·t per unit circumference EXACT — with the
  2πr factor fix in the integrand).
- **DOES NOT CLOSE** (recorded fronts, out of scope): the Professional's
  EXACT statics (requires internal-force integration — recommended as the next batch), SRI hex8 3D, and
  mixed-scheme section shear (2D ±30%, 3D 0.08·P).

---

## 11. POST-L5 (2026-08-28) — element internal forces (equilibrium)

**Status**: L5 of the materi_stress_force sub-sprint implemented section
statics using element INTERNAL FORCES (the Professional family): the section
reads the resultants of f_elem = ∫Bᵀσ dV
(the consistent nodal forces of the IP field) at the face nodes —
the free-body statics of the loads, EXACT for σ states
in equilibrium (the result L4 identified as the Professional route:
"su estática NO viene del campo σ crudo").
Re-run: `TOCHNOG_PROF_BIN=... scripts/compare_professional.sh`
(2026-08-28T17:59Z; ratios on the `s` components = magnitudes).

### 11.1 Harness results (GNU POST-L5 vs Professional)

| model | pre-L5 | POST-L5 | Professional | note |
|---|---|---|---|---|
| `gforce7q4` (2 quad4) | N 0.88×, V 1.79×, M 0.0324× | **N 1.0000× (12.34), V 1.0000× (100), M 0.9984× (4992)** | EXACT | the internal forces of the EQUILIBRATED locked solution satisfy free-body statics: N/V EXACT and M at 99.84% (lock lives in the σ field and deflection, not in the section forces) |
| `gffq4` (10 quad4) | 0.197× (violates pL²/8) | **M_end −1.0000× (824.99), M_center 0.9987× (424.46); \|M_e\|+\|M_c\| = 1249.45 = pL²/8 at 0.9996** | 1250 EXACT | the static identity is satisfied (previously 0.197×); the individual values are those of a deep beam (825/425) because free-body statics do not depend on the element formulation |
| `gforce7` (2 quad9) | N 1.2365×, V 2.7167×, M 0.9976× | **N/V/M = 5.0000× (61.7/500/24955)** | EXACT | MEASURED LIMITATION: the weak resultant of internal forces is the free-body statics ONLY when the σ field is in equilibrium; the σ state of the gforce7 run (30 steps, coarse quad9) is NOT (pre-existing — L4 measured it as 1.24×/2.7× through field integration; the equilibrium method makes it explicit). Field integration was LESS sensitive to non-equilibrium; the GNU σ state is the limitation, not the method (the Professional produces σ in equilibrium with its solve) |
| `gforce7_ref` (8 quad9) | N 1.0011×, M 0.9986× | N 1.2500×, M 1.2484×, V 1.2500× | EXACT | same: the multi-step run's σ state is not in equilibrium; the weak resultant amplifies it |
| `gforce10`/`gforce13` (hex8 3D) | N 1.0000× | **N 1.0000× (12.34 EXACT)** | EXACT | axial N is exact; section V/mom are NOT the free-body statics (the zero-ELEMENT_DOF fallback uses recovered nodal σ, whose state is also not in equilibrium: V ≈ 0, mom2 0.99× at z=0 / 0.074× at z=50) |
| `msf_shear` | 0.3846153846 | **0.3846153846 EXACT** | σ_xy EXACT | simple shear, unchanged; moms = 0.1923 (the block reaction couple, see the tests) |
| `msf_tunnel3d` | 0.1 EXACT | **nor 0.09980685, shes 0.0137271, mom1 2.03e-4 — IDENTICAL to the Professional (0.09980686 / 0.013727 / −2.0e-4)** | 0.09980686 / 0.013727 / −2.0e-4 | **the equilibrium method reproduces the Professional's node_dof_calcul DIGIT FOR DIGIT** (L4 field integration gave the prescribed field's analytic value 0.1 EXACT; the Professional and GNU-L5 give the discretized FE value) — the STRONGEST cross-validation of the method |
| `msf_beam2d` (8 quad9, own) | moms 1-3%, shes band ±30% | **moms = P·(8−x) and shes = P EXACT (6 digits) on ALL sections** | (not compared — own model) | exact free-body statics; the field-integration shear band disappears |
| `msf_cant3d_hex27` (own) | mom1 within 9%, shes 0.08·P | **mom1 = P·(L−z) within 1%, shes = P within 4%** | (not compared) | polluted IP shear disappears (the equilibrium resultant) |

### 11.2 How internal forces are calculated (evidence-based decision)

- f_elem[inod, idim] = Σ_ip vol[ip]·(Bᵀσ)[ip, inod, idim] — the
  consistent nodal forces of the IP σ field (ELEMENT_DOF),
  the SAME quantity materi() accumulates in element_rhside with the
  opposite sign. The kinematics replicate pol()/materi(): physical
  derivatives dn = invJ·p, volume w·4·|detJ| (2D) / w·8·|detJ| (3D) with the
  axisymmetric 2π·r factor, and the B matrix from polynom.cc:549-599 (the
  SAME element quadrature rule, incl. SRI-Gauss and the
  axisymmetric 1-point rule).
- The section: R_face = Σ of the internal forces at the face
  nodes = ∫σ·n̂ dA over the face (the consistent-force identity)
  = the free-body resultant of the loads. nor = n̂·R_face/l
  (tension +), she = |t̂·R_face|/l, mom = Σ (n̂·f)·arm/l with the arm
  from the face midpoint (the L3 arm decision). The
  sign is verified against the Professional targets (N compression
  −12.34, M −5000 with t̂ downward: identical to L2-L4).
- SRI quad4: the full-rule shear part is replaced by the
  1-point reduced-shear internal force from the feedback (the
  fixed point K_SRI·u = P): 4·detJ_c·b_shear·mean(σ_xy at the IPs) — the
  modulus cancels (σ_xy = G·γ, the 2×2 Gauss mean of bilinear γ =
  the EXACT centroid value). Without the correction, the SRI section
  would read the K_full (locked) equilibrium.
- EQUILIBRIUM VERIFICATION (the batch criterion): Σ f_elem ≈
  applied loads. Measured through the section forces themselves:
  the msf_beam2d cantilever gives shes = P and moms = P·(8−x) EXACT on ALL
  sections (the clamped face = reaction −P with its
  moment P·L); fixed-fixed gffq4 satisfies the identity |M_e|+|M_c| =
  pL²/8 at 0.9996. The internal forces of an equilibrated solution
  satisfy load statics BY CONSTRUCTION (Σ_elements
  f_elem = −P at the free dofs), independently of the
  element formulation (locked or not).

### 11.3 L5 conclusion (what it closes and what it does NOT)

- **CLOSES**: (a) the implementation of statics using element
  internal forces/equilibrium — the Professional route L4
  identified ("su estática NO viene del campo σ crudo"); (b) the
  STRONGEST cross-validation: msf_tunnel3d = the Professional
  node_dof_calcul values DIGIT FOR DIGIT; (c) EXACT free-body statics
  in equilibrated states: gforce7q4
  N/V EXACT, the gffq4 pL²/8 identity at 0.9996, msf_beam2d
  P·(8−x)/P to 6 digits, msf_cant3d_hex27 mom1 within 1% and shes = P (the
  polluted 0.08·P shear disappears); (d) quad4 lock no longer
  pollutes section forces (the free-body statics of the
  equilibrated solution are exact — lock remains in the deflection and
  σ field).
- **DOES NOT CLOSE** (open front, in the SOLVER — outside post-processing):
  the σ state of coarse multi-step GNU runs with quad9/hex8
  (gforce7 5×, gforce7_ref 1.25×, gforce10/13 V/mom) is NOT in
  equilibrium with the loads (the L4 baseline already measured this as
  N 1.24×/V 2.7× pollution through field integration; the weak
  resultant amplifies it). The Professional's exact statics on THOSE
  meshes require the solve to produce σ in equilibrium (Bᵀσ = P) —
  the route belongs to the mixed solver, not the section. SRI hex8 3D remains
  pending.

---

## 12. POST-L6 (2026-08-29) — equilibrated σ state: populated 3D ELEMENT_DOF + corrected section kinematics

**Status**: the open L5 front ("el estado σ de los runs gruesos
NO está en equilibrio — Bᵀσ = P requiere la vía del solver mixto") is
CLOSED with two POST-PROCESSING/output fixes, not solver fixes: (a) the
ELEMENT_DOF of 3D models with `derivatives` never received the constitutive
σ (the L4 "inc_ept=0" mystery — mechanism measured in
DIAG §13.1: materi.cc:850 wrote to slot `stres_indx/nder + j`
instead of `stres_indx + j·nder`, and with nder=5 σ fell into the
displacement block; the stress-block restore read only 9 slots —
partial — and the epe/epp/epi ranges with -1 indices captured slots
[0,8)); (b) the 2D section internal forces (L5) were integrated with
the inverse of the TRANSPOSED Jacobian (cross terms invjac[1]↔[2]
swapped in msf_element_internal_forces_2d) — a mesh-dependent
amplification factor (5× for the 50×10 gforce7 elements,
5/4× for the 12.5×10 gforce7_ref elements) that did NOT exist for
diagonal Jacobians (quad4, square quad9) or in 3D (full
matrix-vector product). The σ field WAS in equilibrium: solver
residual 2.19e-13, vely(x=50) = −0.01154 ≈ 0.01138 analytic, nodal
σxx = ±301 ≈ ±300 analytic. Re-run:
`TOCHNOG_PROF_BIN=... scripts/compare_professional.sh` (2026-08-29T05:54Z).

### 12.1 Harness results (GNU POST-L6 vs Professional)

| model | POST-L5 | POST-L6 | Professional | note |
|---|---|---|---|---|
| `gforce7` (2 quad9) | N/V/M 5.0000× | **N 1.0000× (12.34), V 1.0000× (100), M 0.9984× (4992)** | EXACT | free-body statics of the equilibrated state — the 5× was L5 kinematics (DIAG §13.2), not non-equilibrium |
| `gforce7_ref` (8 quad9) | N/M/V 1.2500× | **N 1.0000×, V 1.0000×, M 0.9987×** | EXACT | same (5/4× factor from the same kinematics) |
| `gforce7q4` (2 quad4) | N 1.0000×, V 1.0000×, M 0.9984× | **byte-identical** | EXACT | diagonal Jacobian: corrected kinematics are identical |
| `gffq4` (10 quad4) | pL²/8 identity 0.9996 | **byte-identical** | EXACT | same |
| `gforce10`/`gforce13` (hex8 3D) | N 1.0000× (L4 fallback) | **N 1.0000× (real ELEMENT_DOF — fallback no longer triggers)** | EXACT | the inc_ept=0 mystery is closed: constitutive σ reaches the IPs; 3D section V/mom remain ≈ 0 (3D-face front in post-processing, not the scheme — the y-loaded cantilever msf_cant3d_hex27 DOES give shes = P within 4%) |
| `msf_shear` | 0.3846153846 EXACT | **EXACT, unchanged** | σ_xy EXACT | — |
| `msf_tunnel3d` | = Professional digit for digit | **unchanged** | 0.09980686 | — |

### 12.2 Equilibrium verification (the batch criterion)

Bᵀσ − P residual measured with ELEMENT_DOF internal forces
(corrected kinematics, gforce7): Σ f_elem = −P at the free dofs and
clamped-end reactions (12.34, 100) equal to the loads —
Bᵀσ = P within solver tolerance (1e-5) BEFORE and AFTER the
batch: the σ state of the staggered scheme with the C/D fix was ALWAYS
in equilibrium; the "5×" was the L5 reading. Reading residual:
61.7/500/24955 (5×) → 12.34/100/4992 (1.0000×/1.0000×/0.9984×).

### 12.3 Suite

209/209 runs + file checks OK in a clean build. Checks
updated WITH justification (calibrated against the partial σ restore
of models with `derivatives`, which lost σyy/σxy... for nder=4 —
the restore now reads the full 6·nder block): mesh_act_grav
(velx −0.95 → +1.3333 — the physical sign of the +x gravity ramp: elastic
displacement u = F·L/(E·A) = 1000·1/1000 = 1), cmat_gate
(sigxy −88.39 → +9.09 — linear shear with the first capped step;
the A/B |sigxy| > 1.0 is preserved) and qsri3d_beam (section moments
710/711 now read free-body statics P·L = 0.08
for SRI and OFF — the SRI discriminator is target deflection,
0.897× vs 0.221× for EB). Times: worst case 6 s per test (120 s
timeout without risk).

### 12.4 L6 conclusion (what it closes and what it does NOT)

- **CLOSES**: (a) the L4 inc_ept=0 mystery (ELEMENT_DOF of 3D
  models with `derivatives` is zero) — complete mechanism: wrong
  write slot + one-iteration lag + partial restore —
  fixed in materi.cc:850/elem.cc; (b) the L5 "no-equilibrio" — the
  σ field was in equilibrium, the 5× was transposed 2D-section
  kinematics (fix in msf_element_internal_forces_2d); (c) the last
  harness gap: gforce7/gforce7_ref at 1.0000× without the 3D fallback.
- **DOES NOT CLOSE** (recorded fronts, out of scope): V/mom of the
  3D section in axial-load models (gforce10/13 — the 3D face/arm
  in post-processing, not the scheme), SRI hex8 3D with zero-energy
  modes, and shear pollution of raw Q4 σ_xy.

---

## 13. Sprint 12 batch 1 — the 3D section frame: HARNESS CLOSURE (2026-08-29)

The last front in §12.4 (V/mom ≈ 0 in gforce10/13) was a section
FRAME problem, not a scheme problem. Full autopsy with the
Professional as judge (its binaries include symbols; behaviour
was measured black-box by moving its `reference_point`):

### 13.1 The three findings

1. **INPUT BUG (our conversion)**: the Professional's `force10.dat`
   contains `post_calcul_materi_stress_force_thickness_switch
   -yes` (and `plot_switch -no -yes -yes -yes`); our
   `gforce10/13.dat` conversion had OMITTED them. MEASURED: without the switch, the
   Professional ITSELF gives the broken frame (vectors ≈ 0, moment in
   slot mom2, she ≈ 0) — exactly what I saw in the GNU. The
   10×10 square section of force10 TIES the manual 6.917 extent rule
   (short/long), and the Professional model
   NEEDS the switch.
2. **CODE BUG (GNU)**: face-corner extraction
   `corners = [0, npol-1, npol(npol-1), nface-1]` over LEXICOGRAPHIC
   edge tables made `corner3−corner0` = the face DIAGONAL
   (e2 was never an edge). With `-yes`, the diagonal (always the
   longest) won the extent rule → frame ROTATED 45° (t =
   diag(x̂+ŷ), nors = 17.45 = 12.34·√2). Fix: the quad loop
   [00,10,11,01]; normal n = e1×e2 does not change orientation (the
   old diagonal ran along e1+e2).
3. **CONVENTIONS (GNU → Professional)**: (a) the square-face
   tie is broken by the REFERENCE POINT (the edge best aligned
   with the reference-point direction wins — the Professional
   resolves the same tie toward ŷ in force10, measured); (b) t points
   TOWARD the reference point (measured by moving it: orig → t=+ŷ, refx →
   t=−ŷ — always toward; our "away" orientation inverted EVERY
   directional component); (c) the moment arm is (midpoint −
   node), not (node − midpoint); (d) `*_s` items are SIGNED
   scalars (nors = −12.34 in compression), not |value|.

### 13.2 The POST-batch harness — CONVERGED (ratios +1.0000, signs included)

Re-run: `TOCHNOG_PROF_BIN=... scripts/compare_professional.sh`
(2026-08-29T08:5xZ):

| model | GNU vs Professional (ratio) |
|---|---|
| `gforce7` (2 quad9) | N **1.0000** V **1.0000** M **0.9984** |
| `gforce7q4` (2 quad4) | N **1.0000** V **1.0000** M **0.9984** |
| `gffq4` (pL²/8 identity) | ends **1.0000**, centre 0.9987, identity 0.9996 |
| `gforce7_ref` (8 quad9) | N 1.0000 M 0.9987/0.9972 V 1.0000 |
| `gforce10` (hex8 3D) | nory **1.0000** shey **1.0000** mom1y **1.0000** |
| `gforce13` (hex8 3D) | nory **1.0000** shey **1.0000** mom1y **1.0000** |
| `msf_tunnel3d` (hex27) | nory **1.0000** (0.0998068555 vs 0.0998068556 — the SAME FE value) |

The three 3D values targeted by the batch are EXACT to the printed
precision: `nory = −12.340000001 / −12.3399999996`,
`shey = −99.9999999862 / −100`,
`mom1y = −5000 / −5000`. L5 internal-force statics give the
EXACT free body in 3D too. The tunnel changed from "0.1 analítico
vs 0.0998 Professional" to values IDENTICAL to 9 digits.

### 13.3 Documented residuals (non-blocking)

- gforce7 node 7 (2D, loaded corner): cross components
  norx/shex/momx ≈ 5% (0.62/−5.0/250 vs 0 in the Professional) — the
  quad9 boundary σ pollution already documented by the baseline
  (§3); the main items (nors/shes/moms) are at 0.998-1.0000×.
- The Professional-noswitch on a square section gives the broken frame
  (arbitrariness of its tie-break); the GNU with the reference-point
  tie-break gives the correct frame ALSO without the switch —
  a deliberate, documented divergence (better behaviour on degenerate
  input).
- Suite 209/209 + ALL file checks OK in a clean build;
  signed-s-item checks compare magnitudes (the sign depends
  on each model's reference point; this harness certifies sign
  convergence).
