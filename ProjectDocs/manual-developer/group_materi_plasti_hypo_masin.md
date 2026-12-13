# group_materi_plasti_hypo_masin

## Files and functions

- `masin.c` — **new pure-C port** of the reference Fortran `umat_hcea.for`
  (Tamagnini, Sellari, Masin, von Wolffersdorff; GPL). ~1060 lines.
  - `masin_umat()` — single integration-point update (Abaqus UMAT interface):
    `stress[6]`, `statev[16]`, `ddsdde[36]`, `dstran[6]`, `dtime`, `props[29]`,
    `testing`, `error`.
  - Internal: `get_tan()` (constitutive tangent L/H/M/N), `get_F_sig_q()`,
    `rhs()`, `rkf23_update()` (adaptive Runge-Kutta-Fehlberg 2/3 with
    substepping), `check_RKF()` (admissibility), `perturbate()` (tangent),
    `norm_res()`, `inv_sig()`, `inv_eps()`, `solout()`, `calc_statev()`.
  - Validated against the Fortran reference to `5e-7` on three strain paths
    (isotropic, triaxial, anisotropic; see `validation-suite/reference-masin/`).
- `masin_visco.c` — **new pure-C port** of the visco extension
  `umat_visco.f` (Jerman & Masin 2020, GPL). Same skeleton as `masin.c` but:
  - `NASV=10` (2 extra state slots; `materi_history_variables >= 10`).
  - `inv_sig()` computes rotated invariants (`sig_rot` from the shear-band
    angle `beta`, `cos3t_rot`, `I1rot/I2rot/I3rot`).
  - `get_tan()` uses `Fmfactor_rot` (rotated Matsuoka-Nakai), `ocparam`
    (parms[21]) instead of ocrcs=2, and the LD approach: `gama`
    (flow-direction angle, auto-initialized from `tangama` when < -pi/2),
    `hypo_Dsom_ld`, `wy`/`acorrwy`, and the `LL_unl`/`LL` split.
  - `get_F_sig_q()` divides `deps` by `dtime` (rate formulation), scales by
    `Dref`, and re-multiplies — the rate-dependent visco response.
  - `masin_visco_umat()` reduces `phi_c` by `beta` (shear-band softening)
    and reads e0/OCR from `props[27]`.
  - Validated against `umat_visco.f`: identical `sig11=-82.5684` at step 20.
  - `masin_niemunis_visco_umat()` — the **Niemunis visco law** (`Dr Iv`)
    implemented from the professional manual theory (no reference UMAT
    exists; the soilmodels "Niemunis" page is the unrelated High-Cycle
    Accumulation model). Computes `L = fb*Lhat`, the flow rule `m`, the
    Niemunis `OCR = pe/pe+` and the creep rate `Dr*(1/OCR)^(1/Iv)`. The
    internal parameters default to clay values: `lambda=lambda*`,
    `ee0=e_initial`, `pe0=p_initial`, `betaR=1`. The creep exponent is
    clamped (`creep_rate <= 1e3*Dr`) to keep the simplified defaults stable.
- `masin_basic.c` — **new pure-C kernel** for the five-parameter Masin
  (2005) basic route, from Appendix C, Eqs. (73)-(85). Deliberately separate
  from `masin.c` (HCEA) and `masin_visco.c`.
  - `masin_basic_umat()` — Abaqus-style update: `stress[6]`,
    `statev[6]` = void ratio `e`, `statev[13]` = sensitivity `s`, `ddsdde[36]`,
    `dstran[6]`, `props[29]`. The kernel reads `props[0]=phi_c, [2]=lambda*,
    [3]=kappa*, [4]=N, [5]=r` and the structure parameters
    `props[7]=k, [8]=A, [9]=s_f`.
  - Internal: `mb_dot()`/`mb_det()` (Voigt6 metric with the factor 2 on the
    shear slots), `mb_rate()` (the Appendix C rate law plus the structure
    terms), `mb_integrate()` (fixed 32-substep third-order Runge-Kutta, now
    integrating `e` and `s`), and a numerical algorithmic tangent (central
    difference, `eps=1e-7`).
  - Source-grounded fixes: (1) the m-tensor Eq. (15) uses `T_hat:T_hat` in
    the numerator and denominator (`that2 = mb_dot(that, that)`), not the
    `T_hat*` variants; (2) the `cos3theta` invariant `tr(T_hat^3)`
    (Eq. 82 / manual Eq. 17) expands its cross terms with coefficient 3
    (`3*a12^2*(a11+a22) + 3*a13^2*(a11+a33) + 3*a23^2*(a22+a33) +
    6*a12*a13*a23`), not 2.
  - **Structure (sensitivity) extension** (manual "Masin law" Eqs. 12-21 +
    Masin 2007 CGJ 44(5) Eq. 8): `structure_on = (s >= 1.0)`. When active,
    `mb_rate()` computes `Si = (s - k(s - s_f))/s` (manual Eq. 13), uses
    `kappa* Si` in `alpha` (Eq. 18), divides `c1` by `Si` (Eq. 19), multiplies
    `fs` by `Si` (Eq. 12) and divides the `fd` bracket by `s`
    (`fd = (2p/(s p*_e))^alpha`, 2007 Eq. 8; the manual prints the reference
    `s=1` form). `mb_integrate()` carries `s` through the same RK3 stages with
    `sdot = -(k/lambda*)(s - s_f) sqrt((trD)^2 + (A/(1-A))(2/3)||devD||^2)`
    (manual Eq. 21). When `structure_on` is false the code path is the exact
    original expression (`si = 1`, reference `alpha`/`c1`/`fs`/`fd`,
    `sdot = 0`), so the non-structure route is bit-identical.
  - `hypoplas.cc` dispatches the basic route
    (`!hypo_masin_clay && !hypo_masin_visco && !hypo_masin_visco_jm`) to
    `masin_basic_umat()`; `makefile` adds `MASIN_BASIC_SRC=masin_basic.c`
    and `masin_basic.o` to the link.
  - Intergranular strain (K14, 2026-11-30): `hypoplas.cc` copies
    `group_materi_plasti_hypo_strain_intergranular` into `props[10..14]`
    (R, m_R, m_T, beta_r, chi; theta unused) and sets `props[15] = 1`; the
    delta travels in `statev[0..5]` like the clay route (epi dof or legacy
    `hisv[0..5]`). `mb_rate_igs` applies Niemunis & Herle on the Appendix-C
    rate: L:x = (rate(x) - rate(-x))/2 and N|d| = (rate(d) + rate(-d))/2
    from `mb_rate`, rho = |delta|/R capped at 1 in the stiffness;
    `mb_integrate` carries delta through the same RK3 substeps and scales it
    back to R when the explicit update overshoots. `hyhis7` = |delta|/R.
    Without the record (`props[15] = 0`) the path is the original one.
- `hypoplas.cc` — dispatch block for `GROUP_MATERI_PLASTI_HYPO_MASIN`:
  reads parameters, converts tensors 3x3(row-major) to/from Voigt6, maps
  `hisv` to/from `statev`, calls `masin_umat()`, writes back
  stress/tangent/history.
- `tochnog.h` / `tochnog-mod.h` — enum entries:
  `GROUP_MATERI_PLASTI_HYPO_MASIN`, `_STRUCTURE`, `_OCR`,
  `CONTROL_MATERI_PLASTI_HYPO_MASIN_OCR_APPLY`, `_MASIN_CLAY`,
  `_MASIN_CLAY_ADVANCED_PARAMETERS`, `_MASIN_CLAY_AVANCED_DIRECTION`,
  `_MASIN_CLAY_OCR`, `_MASIN_CLAY_STRUCTURE`,
  `CONTROL_MATERI_PLASTI_HYPO_MASIN_CLAY_OCR_APPLY`,
  `_HYPO_STRAIN_INTERGRANULAR_MASIN_CLAY` (same order, must stay in sync).
- `database.cc` — keyword registrations:
  - `group_materi_plasti_hypo_masin`: DOUBLE, length 5.
  - `group_materi_plasti_hypo_masin_structure`: DOUBLE, length 3.
  - `group_materi_plasti_hypo_masin_ocr`: DOUBLE, length 1.
  - `control_materi_plasti_hypo_masin_ocr_apply`: INTEGER, CONTROL class.
  - `group_materi_plasti_hypo_masin_clay`: DOUBLE, length 5.
  - `group_materi_plasti_hypo_masin_clay_advanced_parameters`: DOUBLE, length 4.
  - `group_materi_plasti_hypo_masin_clay_avanced_direction`: INTEGER, length 1.
  - `group_materi_plasti_hypo_masin_clay_ocr`: DOUBLE, length 1.
  - `group_materi_plasti_hypo_masin_clay_structure`: DOUBLE, length 3.
  - `control_materi_plasti_hypo_masin_clay_ocr_apply`: INTEGER, CONTROL class.
  - `group_materi_plasti_hypo_strain_intergranular_masin_clay`: DOUBLE, length 7.
- `check.cc` — requires `materi_stress` and `materi_history_variables`.
- `Makefile` — `MASIN_SRC=masin.c`, `MASIN_OBJ=masin.o`, compiled like
  `hypo.c` (pure C, no f2c); `-lm` already in the link line.

## Implementation details

- **Parameter mapping** (the 5-record values do NOT map 1:1 to `props`):
  `group_materi_plasti_hypo_masin` / `_clay` = `phi_c lambda* kappa* N r/nu_pp`
  is read into a temp array, then `props[0]=phi_c, props[2]=lambda*,
  props[3]=kappa*, props[4]=N, props[5]=r|nu_pp`. `props[1]=p_t` is reserved
  for the cohesion shift (kept 0). `GET_AND_CHECK` needs the explicit
  length (5).
- **Clay anisotropic mapping** (P4-B2a):
  - `_clay_advanced_parameters` = `alpha_G alpha_f ay oc` is read into
    `props[6]`, `props[20]`, `props[22]`, `props[23]` (in that order).
  - `_clay_avanced_direction` `diri` (0/1/2) maps to `props[17]=diri+1`.
  - `_clay_structure` fills `props[7,8,9]=k,A,s_f`.
  - `alpha_E`/`alpha_nu` stay 0 -> the kernel auto-derives them
    (`alpha_E=alpha_G^1.25`, `alpha_nu=alpha_G`).
  - In `masin.c`, `ay`/`oc` are read from `parms[22]`/`parms[23]` with
    defaults 0.30/2.0 when absent (both in `get_tan` and `check_RKF`).
- **Intergranular strain masin clay** (P4-B2b):
  `_strain_intergranular_masin_clay` = `R A_g n_g m_rat beta_r chi [theta]`
  maps to `props[10]=R, [13]=A_g, [14]=n_g, [15]=m_rat, [11]=beta_r,
  [12]=chi`. `A_g>0` activates the kernel `istrain=1` branch (small-strain
  stiffness). `theta` has no direct slot (the kernel interpolates with chi).
- **Defaults** applied: `props[6]=1` (alpha_G isotropic), `props[9]=1`
  (s_f), `props[13]=0` (A_g: intergranular strain off), `props[17]=3`
  (vertical direction z), `props[22]=props[23]=0` (ay/oc kernel defaults).
- **History layout** (`materi_history_variables >= 8`):
  `hisv[0..5]`=intergranular strain, `hisv[6]`=e, `hisv[7]`=sensitivity.
  The Fortran reference defines `move_asv_hcea` (which negates the
  intergranular strain) but NEVER calls it in the integration path
  (`iniy_hcea` copies `asv` directly); therefore no sign flip is applied.
- **Tensor conversion** (3x3 row-major -> Voigt6):
  `mstress[0]=sig[0], [1]=sig[4], [2]=sig[8], [3]=sig[1], [4]=sig[2],
  [5]=sig[5]`; symmetric on output. Same for strain.
- **Tangent conversion** (Voigt6 ddsdde -> 3x3x3x3 Chypo): uses the Voigt
  index map `vi[0][0]=0, vi[1][1]=1, vi[2][2]=2, vi[0][1]=3, vi[0][2]=4,
  vi[1][2]=5` (symmetric pairs).
- **Stress accumulation** follows the `hypo_` pattern:
  `new_sig += stress_total - rotated_old_sig` (incremental formulation;
  `formulation==TOTAL` is rejected).
- The kernel is called with `testing=0` (strict tolerance `tolintT=1e-3`,
  `maxnint=10000`). The internal adaptive substepping resolves the strain
  increment regardless of the global `control_timestep`.

## Validation

- Kernel: `validation-suite/reference-masin/` holds the Fortran reference
  driver (`masin_ref_driver.f90`), the UMAT source (`umat_hcea.for`) and the
  generated reference strain paths (`iso_path1.txt`, `iso_path2.txt`,
  `aniso_path2.txt`). The C port reproduces them to `5e-7` (the residual is
  only the Fortran print precision `E20.10`).
- End-to-end (single quad4, laterally confined biaxial path):
  - `hypomasin1.dat` (basic law): `sigxx=-340.7` (reference -334.8, +1.8%),
    `hisv6=0.6333` (reference 0.6663, -5%).
  - `hypomasin2.dat` (clay anisotropic, `alpha_G=2`): `sigxx=-429.6`
    (reference -418.6, +2.6%). The void ratio is identical to the isotropic
    case (anisotropy only affects the deviatoric response).
  - `hypomasin3.dat` (intergranular strain): `sigxx=-155.8`, `hisv6=0.6932`.
    NOTE: the kernel matches the Fortran reference (sig11=-195.4 at 20
    steps), but the FE end-to-end result differs (~20%) because the
    intergranular stiffness is sensitive to the equilibrium iterations
    inside each substep (each Newton iteration re-integrates with the delta
    of the previous iteration but the stress of the start of the step).
    The basic/anisotropic paths agree closely because they are not
    path-history-sensitive in the same way.
  - `hypomasin4.dat` (visco JM, `Dref=0.5`): `sigxx=-82.88` (Fortran
    reference -82.57, +0.4%), `hisv6=0.6932`. The JM kernel relaxes the
    stress under constant strain rate, matching the Fortran `umat_visco.f`
    (identical at the driver level: sig11=-82.5684).
  - `hypomasin5.dat` (Niemunis visco, `Dr=1e-6 Iv=0.1`): `sigxx=-104.1`.
    No numeric reference exists (theory-only implementation); the test pins
    the value and guards against regressions of the creep formulation.
- Regression: hypo1-4 still pass (wolfersdorff unaffected).
- **Basic route (Masin 2005), integrated with the R2 reference-geometry
  strain** (2026-09-13): end-to-end `hypo7`/`hypo9` (drained axisymmetric
  triaxial, `-updated_linear`) reproduce the Professional within the target
  tolerance. `sigyy` / `e`: hypo7 `-231.789` / `1.110832` vs Professional
  `-231.809` / `1.110746`; hypo9 `-231.789` / `1.110832` vs `-231.811` /
  `1.110740`; target `±0.1` → both PASS. The `ts3` cross-term fix is inert
  for the axisymmetric tests (zero shear).
- **Structure (sensitivity) evolution Eq. (21)** (`5a98958`, 2026-09-13):
  `hypo8` (Pisa clay, structure `k=0.4 A=0.1 s_f=1`, `e0=1.03`, `s0=2`)
  now passes: `rc=0`, `sigyy=-230.534`, `e=1.284535`, `s=1.609220` vs
  Professional `-230.588` / `1.284286` (target `-230.58 ±0.1`). Before the
  fix `s` stayed at `2.0` and `sigyy=-227.984`. The modification is gated on
  `s >= 1`, so `hypo7`/`hypo9` (no structure record, `hyhis4=0`) are
  numerically unchanged (`.dbs` identical except the nondeterministic
  `time_calculation`). Regression: sfnet 197-test classification identical
  to the a02e7c2 baseline (160 PASS / 37 RUNFAIL / 0 PARSE); hypo1-4 `.dbs`
  byte-identical to both the integrated and the a02e7c2 identity baselines;
  internal suite 16/16 (clean build). Evidence:
  `evidence/structure-eq21/`.
- Corpus vs the Professional (re-measured 2026-09-06 after the hypo_ ABI
  fix of hypoplas.cc; values unchanged by the fix — the deviations are
  genuine kernel-level gaps, not memory contamination): hypo7/8/9
  (masin clay) `sigyy` -224.08/-216.29/-224.08 vs Professional
  -231.81/-230.59/-231.81 (3-6 %, targets tol 0.1, rc=1); hypo12 (masin
  visco JM, probe sin `print_apply -no` para volcar .dbs) `sigyy`
  -282.46 vs Professional -143.49 con "iterative solver broke down" en el
  camino (hyhis0 0.5906 estable); hypo13 (Niemunis visco) aborta con
  "severe error in Masin hypoplasticity" tras desbordar la razón de vacíos
  (hyhis0 ~1.86e14) — calibración visco PENDIENTE (no recalibrada en este
  lote). Los targets Pro de hypo12/13 son -143.495635 (tol 1e-3) y
  -144.49 (tol 1e-2).
- **Diag 2026-09-07 (see hypoplasticity_kernels.md): the hypo7/8/9 corpus
  gap is upstream of the kernel.** Truncation series of the SAME .dat
  (axisym + materi_velocity_integrated + group_materi_memory
  -updated_linear) show the codes accumulate different strain states:
  Professional eptyy = -0.300000000000 exactly (linear strain increments)
  vs GNU eptyy = -0.35657 = -ln(1-0.3) (strain increments evaluated in the
  current geometry -> logarithmic accumulation). The void ratio integrated
  by the masin kernel is consistent with each imposed path (Professional e
  1.03->1.1107, GNU 1.03->1.1263 with a deeper dip 0.941 vs 1.006), and
  the 3-6% sigyy deviation follows from the different paths. The masin.c
  kernel itself is not at fault (validated vs umat_hcea.for to 5e-7 at
  driver level; removing materi_strain_plasti changes nothing). The
  -updated_linear strain accumulation lives upstream of the
  hypoplasticity dispatch and must be aligned there (kinematics owner).

## External dependencies

- `masin.c` is self-contained (only `<math.h>`, `<stdio.h>`, `<stdlib.h>`);
  no f2c, no tochnog headers. The `masin_umat` prototype is declared
  `extern "C"` in `hypoplas.cc`.
- Core `db()`, `db_active_index()`, `pri()`, `array_add`/`array_subtract`
  from tochnog.

## Integration through `hypo_` (2026-12-13, feature hypo-step-doubling T4)

Decoded from the Professional 02-08-2026 binary: every Masin law is
integrated inside `hypo_law` (`inc_sigma`), with the step doubling, the
per-step void ratio and the once-per-step intergranular strain of the von
Wolffersdorff route. `masin.c` RKF23, `masin_basic.c` (32 RK3 substeps)
and `masin_niemunis_visco_umat` are not used on these routes any more.

- Basic law: `hypo_` type 3, `hypo.c` `masin_basic_ln`. In each substep
  the structure is updated first (s_new = s_old + sdot dt) and the stress
  rate uses s_new.
- Clay law and clay visco: `hypo.c` calls `masin.c` `get_tan` through
  `masin_clay_rate`. G0 is raw (no 0.96 factor on this path,
  `masin_g0_soft` only for the old kernel); rho and the intergranular
  direction come from `hypo_igs_step`; m_R and m_T use the mean stress at
  the start of the step (`masin_mr_p > 0`). Visco: alpha_f = 1/Iv, rate
  L:D + fd N Dr.
- Post-processing: `hyhis1` = h; `hyhis2` and `hyhis5` from the start
  stress of the last half step with the new void ratio (PIRAD); `hyhis3`
  the size of the tangent M; clay `hyhis7` = |h|/R.
- `-no` (C113): the routed laws honour it; under `-no` the intergranular
  strain is integrated in one sub-increment (Professional nsub 1), which
  also fixed von Wolffersdorff with intergranular strain under `-no`
  (`hypo2`/`3`/`4`: 1.3e-2 / 2.7 / 7.6e-4 -> 5e-9 / 5e-8 / 3e-9).
- Verified against the Professional (max relative node_dof difference,
  stress, before -> after): `hypo7` 8.6e-5 -> 4.3e-13, `hypo8` 2.4e-4 ->
  1.3e-12, `hypo9` 9.9e-5 -> 8.6e-13, `hypo12` 3.9e-6 -> 2.1e-13 (its
  target now passes, C22), `hypo13` 4.9e-3 -> 2.8e-12; hyhis to 4e-12
  (`hyhis2` 4.9e-10). `-no`: `hypo7` 8.6e-13, `hypo12` 1.3e-12, `hypo13`
  2.8e-13. `hypo9 -no` and `hypo12` with n_g 0.5 are chaotic in the
  Professional itself (an input change of 1e-12 moves it by 1e-2).
- Tests: `hypo_step_doubling_masin1`, `_masin_igs1`, `_masin_clay1`,
  `_masin_visco1`, `_masin_no1`, `hypo_step_doubling_igs_no1` (Professional
  targets, RED on the T3 binary).
- Clay with structure (2026-12-13, feature hypo-step-doubling T10):
  `hypo_` type 4 with `data[31]` (`hdata[30]` = `struct_active`, ndata
  31). As the basic law, `hypo.c` `masin_structure_update` (shared with
  `masin_basic_ln`) moves s (hyhis4, active for s >= 1) first in every
  substep, and `masin_clay_rate` passes the new s to `get_tan` (`q[7]`:
  N*, Stf, lambda*/Stf in fs and fd). m_R uses the plain lambda*
  (`masin_mr_plain`, set only by `masin_clay_rate`; the kernels keep
  lambda*/Stf). `hyhis5` (OCR) takes the factor s (p_e of N + lambda*
  ln s). Verified on `other/hypo12` with its structure record, 100 steps
  (relative node_dof stress difference, before -> after): with the clay
  intergranular strain 5.3e-3 -> 8.0e-13, without it 2.2e-4 -> 2.9e-12,
  clay visco with structure 8.6e-2 -> 1.8e-12, `-no` 4.8e-4 -> 3.9e-12
  and with the intergranular strain 3.7e-1 -> 3.7e-12; every hyhis slot to
  3e-12. With lambda*/Stf in m_R the intergranular case stayed at 3.4e-3.
  Test `hypo_step_doubling_masin_structure1`.
- Not routed: `visco_jm` (the Professional 02-08-2026 has no such record:
  "I do not know : group_materi_plasti_hypo_masin_clay_visco_jm"; GNU
  extension, unchanged kernel) and clay visco with clay intergranular
  strain (the Professional rejects the combination).

## Hardcoded parameters / pending refactorings

- `mtesting=0` is hardcoded; the PLAXIS first-call loose-tolerance mode
  (`testing=1`) and the stiffness-only mode (`testing=2`) are not exposed.
- **Intergranular strain end-to-end discrepancy (P4-B2b)**: the kernel matches
  the Fortran, but the FE result in `hypomasin3.dat` differs (~20%). Root
  cause hypothesis: the equilibrium iterations inside each substep re-integrate
  with the intergranular delta of the previous iteration while keeping the
  stress of the start of the step, damping the small-strain stiffness. A fix
  would pass the converged delta of the substep into the next iteration (or
  store the intergranular tensor in `old_epi`/`new_epi` and use
  `materi_strain_intergranular`). NOT yet done.
- The Niemunis visco law (`Dr Iv`) is implemented from the manual theory
  with clay-derived defaults for `ee0/pe0/lambda/betaR` (the manual exposes
  only `Dr Iv`). There is NO reference UMAT to validate it numerically; the
  regression test pins the behaviour and the creep exponent is clamped for
  stability. If a reference implementation is later found, it should be
  ported and validated the same way as the JM kernel.
- `materi_history_variables >= 8` is enforced with an explicit error; the
  check could be lifted to a softer warning for backwards compatibility.
- The `OCR` initial-void-ratio formula duplicates the Fortran; verify against
  the Fortran when the OCR path is exercised.
- `theta` in `_strain_intergranular_masin_clay` is accepted but unused (the
  kernel interpolates with chi).
- `masin.c` uses fixed `props[29]` and `statev[16]` sizes; refactor to
  structs if more variants (strength reduction, visco) are ported.
- **Basic route**: the structure evolution Eq. (21) is implemented
  (`5a98958`). Intergranular strain is still not available for the basic
  route (the basic kernel has no `istrain` branch). The manual Eq. (12) does
  NOT print the pyknotropy modification of Masin (2007) Eq. (8); it was
  taken from the paper referenced by the manual ([12]) and validated
  end-to-end against `hypo8`.

- **hyhis post-processing slots (F4 T6a, K14a)**: `hypoplas.cc`, after
  the kernel call, only with `materi_plasti_hypo_history`. HCEA kernels
  (`masin_umat`, `masin_visco_umat`, `masin_niemunis_visco_umat`):
  `hyhis1` = statev[12] (dtsub, time units), `hyhis2` = statev[10],
  `hyhis5` = statev[14], `hyhis7` = statev[11] (`calc_statev`), `hyhis3`
  = `hypo_masin_stiffness_size` of the central-difference tangent of the
  kernel update at the new state (strain +-1e-8 per column, engineering-shear
  Voigt like ddsdde; 12 extra kernel calls, `hypo12` 1.0 -> 2.4 s). The
  returned ddsdde is m_R L with intergranular strain (157632 in `hypo12`,
  Professional 74297, GNU now 75656); without it the two agree (`hypo13`).
  Basic kernel: phi_mob from the `calc_statev` formula, OCR =
  exp((N - ln(1+e))/lambda*)/p (no s factor: Professional hypo8),
  `hyhis1` = dt / `MASIN_BASIC_NSUB` (32, must equal `nsub` of
  `masin_basic.c mb_integrate`), `hyhis3` from a second
  `masin_basic_umat` call at the new state with a zero strain increment
  (its central-difference tangent is L; tensorial shear columns, factor
  0.5). The extra call about doubles the basic-kernel cost with the
  hyhis layout (Professional hypo7, user time 1.7 -> 3.1 s). Verified against the Professional
  02-08-2026: hypo7/hypo8 (basic) and hypo12/hypo13 (clay) hyhis2/3/5
  to ~3e-4, residuals in "Differences". Read side unchanged (the
  kernels still start from statev[12] = 0).
- Pending refactoring: expose `nsub` of `masin_basic.c` instead of the
  duplicated `MASIN_BASIC_NSUB`; `hypoplas.cc` passes the tensorial
  strain increment (eps_12) to `masin.c`, whose Voigt convention is
  engineering shear (gamma_12 = 2 eps_12): to be checked on a shear path.

## Differences with the Professional version

- **hypoplasticity history slots and stress path** (known difference, not
  decided; AUDIT K14, closed 2026-12-06 with the von Wolffersdorff slots,
  see dev/group_materi_plasti_hypo_wolfersdorff). Since F4 T6a (K14a) the GNU fills the
  post-processing slots like the Professional 02-08-2026: `hyhis2`, `hyhis3`
  and `hyhis5` of `hypo7`/`hypo8` and of the clay law `hypo12`/`hypo13`
  agree to about 3e-4 (hypo7: 23.4037 / 22516.4 / 2.09388, Pro 23.4076 /
  22518.8 / 2.09449). `hyhis1` is the accepted substep h (= Professional
  since 2026-12-13). `hyhis3` of the clay laws is the tangent of the stress
  update since 2026-11-30 (`hypo12` 75656, Pro 74297; before: the m_R L
  stiffness the kernel returns, 157632). Remaining: stress path `hypo3`
  -0.1034 (Pro -0.1629); `hypo10` is the ISA extension
  ([group_materi_plasti_hypo_strain_isa](group_materi_plasti_hypo_strain_isa.md)). Index:
  [DIVERGENCES-PROFESSIONAL.md](../DIVERGENCES-PROFESSIONAL.md).
- **MASIN-IGS-STEP**: class D until 2026-12-13, closed by the owner
  ("Igual que K14b"): the GNU now uses the Professional scheme and its
  step dependence (-102.700 / -103.137 / -103.367 with 1 / 10 / 100 steps);
  a second-order scheme is planned (feature hypo-step-doubling T5).
