# Backlog — open issues after the convergence cycle

Date: 2026-09-16
Branch: `dev/masin-kernel-surface` @ `e9c40c9`

Every remaining non-PASS corpus test and every residual found during the
GNU→Professional convergence cycle, with its symptom, root cause, evidence,
severity, proposed fix and estimated effort. This is the actionable companion
to [CONVERGENCE-CYCLE-REPORT.md](archive/CONVERGENCE-CYCLE-REPORT.md).

## Severity scale

| level | meaning |
|---|---|
| **CRITICAL** | silently corrupts results on common models, crashes on valid input, or blocks a whole feature family with no workaround |
| **HIGH** | a documented feature diverges from the Professional on a reproducible model a plausible user would hit |
| **MEDIUM** | a narrow or legacy divergence, a coverage gap, or a performance cost that affects a common configuration |
| **LOW** | a single test artifact, a stale/malformed input, or a cosmetic/documentation issue |

## Effort scale

| level | meaning |
|---|---|
| **cheap** | under a day, isolated change |
| **medium** | days, one subsystem, needs an A/B corpus run |
| **large** | weeks, cross-cutting refactor or new infrastructure |

---

## Resolved since the cycle snapshot

These items were open when the cycle snapshot (`a1362ef`) was taken and have
since been closed. They are recorded here so the history is complete; the full
acceptance evidence lives in [CORPUS-STALE-TARGETS.md](archive/CORPUS-STALE-TARGETS.md) and
`SEGUIMIENTO-CONVERGENCIA.md`.

### R1. `iface_tangref` — target recalibrated to the honest per-IP value

- **Corpus**: validation-suite 233.
- **Was**: target `element_interface_force_tang2 2 = 10.4025 ±0.2` (pre-`bf74f28`
  scalar "side average, all-against-all" semantics).
- **Resolution**: since `bf74f28` the record is a length-4 per-integration-point
  array; the honest converged per-IP value is `4.9998` (the interface carries the
  applied load 5; all four IPs agree to 4e-9). The target was recalibrated to
  `4.9998 ±0.2` (tolerance kept), a corpus decision like the 14 earlier
  recalibrations.
- **Commit**: `fbcf144`.
- **Evidence**: [CORPUS-STALE-TARGETS.md](archive/CORPUS-STALE-TARGETS.md) §1 (validation-suite 234: 229/5 →
  231/3; the 233 real tests 229/4 → 231/2; sfnet byte-identical).

### R2. `iface_gen_method_gen` — generated element mis-classified as input

- **Corpus**: validation-suite 233.
- **Was**: the reconstruction's drop-list turned the **generated** interface
  element 3 into an input element and dropped the genuine input
  `element_geometry` records, so the target `element_geometry 3 = 10` did not
  exist ("Error in calculation").
- **Resolution**: remove the input `element 3` line and restore the input
  `element_geometry 1 20` / `2 30`; the generator now produces element 3 with
  `element_geometry 3 10`, so the target reads the **generated** record (the run's
  `element_geometry` set is byte-identical to the archive).
- **Commit**: `fbcf144`.
- **Evidence**: [CORPUS-STALE-TARGETS.md](archive/CORPUS-STALE-TARGETS.md) §2.

### R3. `elmethod` / `numit` — lost `-follow_material` reference geometry + initial truss force

- **Corpus**: validation-suite 233.
- **Was**: the reconstruction used the dump `node` (the **deformed** geometry
  under `-follow_material`) as input, and the drop-list removed the initial
  `element_truss_force` self-stress (the dump keeps only the relaxed final value
  ≈0). The secondary velocity targets were therefore unrecoverable.
- **Resolution**: restore the reference geometry (`node_start_refined` is the
  input reference; `top.cc:269`) and derive the initial forces from the
  documented relaxation law `F_init = k·(L_init − L_final)`, `k = E·A/L_init`
  (elmethod 0.123 / 0.246, numit 0.123). The reconstructed inputs reproduce the
  archived `.dbs` byte-for-byte (state and prints).
- **Commit**: `c8ee32e`.
- **Evidence**: [CORPUS-STALE-TARGETS.md](archive/CORPUS-STALE-TARGETS.md) §"`-follow_material` reference geometry
  + initial truss force" (validation-suite 234: 231/3 → 233/1; the 233 real
  tests 233/233; sfnet unchanged).

### R4. Post-solve stress pass cost (old C4) — hoisted out of the loop

- **Corpus**: all models with `materi_stress` + the absolute recovery (e.g. the
  delete/mpc family).
- **Was**: the post-solve stress sync (`dae06a3`) ran a stress-only
  `element_loop()` after every equilibrium iteration, roughly doubling the
  element-assembly cost for those models.
- **Resolution**: the pass was hoisted out of the equilibrium loop (`3957809`,
  docs `e0a3997`): it now runs once per step and assigns the stress dofs directly
  via a stress-only variant of `parallel_new_dof_diagonal`. Measured speedups:
  `large3` 1.23–1.25×, `dynamic8` 1.12–1.21×, `delete3` ~1.14× (small tests are
  startup-dominated). This is improvement item (a) in `IMPROVEMENT-ANALYSIS.md`,
  now marked **DONE**.
- **Acceptance**: mpc5 `sigyy=0.5` at k=1,2,3,5, delete2 `sigxx=0.8`, delete3
  `sigyy=0.6` unchanged; sfnet 197 and validation-suite 233 classification diff
  0; internal suite 16/16. Two non-target derived-dof changes are documented
  (`contact_heatgen` `xsigyy`; `mpc8` `sigxx`, which now matches the Professional
  better).
- **Evidence**: `manual-developer/nodal_stress_post_solve_sync.md`
  §Cost / §Verification.

### R5. Damage stress compounding — legacy 2014 defect (2026-09-29)

- **Corpus**: sfnet `damage1` (target checks `dam` only, so it never failed);
  found by the keyword convergence cycle (`materi_damage_apply` measurements
  of 2026-09-27: `dam` identical to the Professional, `sigxx` not).
- **Was**: `set_stress()` multiplied the carried, already damaged stress by
  (1-d) every step (`sigma_n = (1-d_n)(sigma_{n-1} + C deps)`): the `damage1`
  bar gave `sigxx` 1436.83 instead of (1-d)E eps = 85598.32 (Professional
  85598.32); at constant strain the stress decayed to ~0. Present in
  `Sources-2014.zip`.
- **Resolution**: the effective (undamaged) stress is carried per
  integration point in the internal record
  `element_intpnt_materi_stress_effective`; the damaged stress is
  (1-d) x effective, never divided. Yield test on the damaged stress and
  gated-step semantics measured on the Professional 02-08-2026. Commit
  pending.
- **Acceptance**: `validation-suite/test-2026/damage_stress1.dat`,
  `damage_stress_hold1.dat`, `damage_stress_3d1.dat` pass on the GNU and the
  Professional; validation-suite 233 and sfnet 187/10 classification diff 0;
  the only real `.dbs` change is sfnet `damage1` `sigxx`.
- **Evidence**: `manual-developer/materi_damage_effective_stress.md`.

### R6. `-updated_linear` / `-updated_area` stress rotation and compressibility (2026-09-29)

- **Corpus**: audit cluster K01 (13 tests: Pro `interac1`, `matrix7`; sfnet
  `druckpr1`, `interac1`, `matrix7`, `mohrcou1`, `tria6`; validation-suite
  `mdp_shear`, `mesh_act_grav`, `mshf`, `mshf_nof`, `mstrain_druckprag`,
  `mstrain_druckprag_elast`, all on the converted `-updated_linear` input).
- **Was**: (1) `materi.cc` rotated the `-updated_linear`/`-updated_area`
  stress by `inc_rot`, which `set_deften_etc()` overwrites with the real
  incremental rotation (added by `22801c3`/`a1d9d12`); simple shear
  `druckpr1` gave sigxy 0.0693, sigxx 0.0924 instead of 0.11547 / 0.
  (2) `stress.cc` compressibility of the linear memories used
  `tr(new_epe-old_epe)` with `old_epe` = 0 unless `materi_strain_elasti` is
  initialized, so the total strain was added every step (legacy 2014):
  `interac1` -0.01 instead of -0.005.
- **Resolution**: the linear memories are removed from the rotation list
  (manual Pro 2.2.1: no rotation step); the volumetric increment is
  `tr(inc_epe)/compressibility`. Commit pending.
- **Acceptance**: `validation-suite/test-2026/updated_linear_compress1.dat`,
  `updated_linear_shear1.dat` pass on the GNU and the Professional (rc=1 on the
  pre-fix binary); 9 of the 13 K01 tests now match the Professional in every
  variable, the 4 `-fixed_in_space` validation-suite tests keep a residual
  identical to `-updated_without_rotation`; validation-suite 233 and sfnet
  187/10 classification diff 0, no physical `.dbs` change.
- **Evidence**: `manual-developer/group_materi_memory_updated_linear.md` §5,
  `AUDIT-ALL-VARIABLES-2026.md` K01.

### R7. Static phreatic level without a pressure unknown (2026-09-29)

- **Corpus**: audit cluster K22, Pro `ground18` (`ground8` of the same
  cluster has a pressure unknown and is not affected; see the audit).
- **Was**: with `groundflow_phreatic_level_static -yes` and no
  `groundflow_pressure`, `get_materi_density()` chose the wet density for
  every element (the `NODE_PHREATICLEVEL` record needs the pressure
  unknown) and `materi()` added no pore pressure to the skeleton. Bottom
  sigyy -1995 instead of -1247.5 (analytic -1250).
- **Resolution**: for groups with `-groundflow`
  (`groundflow_static_pressure_group()`), the static total pressure of
  `groundflow_phreatic_coord()` drives the wet/dry choice and acts on the
  skeleton (scaled by `groundflow_pressure_factor`). Commit pending.
- **Acceptance**: `ground18` equals the Professional in every variable;
  `validation-suite/test-2026/phreatic_static1.dat` and
  `phreatic_static_submerged1.dat` pass on the GNU and the Professional
  (rc=1 on the pre-fix binary); validation-suite, sfnet and test-2026
  `.dbs` identical to the pre-fix binary apart from the 2 new tests.
- **Evidence**: `manual-developer/groundflow_phreatic_level_static.md`,
  `AUDIT-ALL-VARIABLES-2026.md` §5.2. Side effect: C10.

### R8. Control records honored for index 0 only (2026-09-29)

- **Corpus**: audit cluster K04, Pro `elasti7` (`control_materi_elasti_k0
  20 -yes`).
- **Was**: `db_active_index( CONTROL_xxx, 0, ... )` tests that exact
  index. `control_materi_elasti_k0` was ignored for any other control
  index (elasti7 sigxx 0 instead of -0.05);
  `control_materi_plasti_hardsoil_gammap_initial` with a non-zero index
  aborted ("Data is allocated in a parallel loop");
  `control_solver_bicg_stop` followed neither the manual nor the
  Professional for mixed indices / with `solver_bicg_stop`.
- **Resolution**: K0 switch read at ICONTROL, and (measured on the
  Professional) applied without a poisson record and to hardsoil
  nu50/nuur; gammap pre-allocation when the record exists at any index;
  bicg stop = control record index 0 overruling the global one (the
  Professional's measured semantics, `47b6fda`), then extended to the
  combined precedence of C13 (commit pending).
- **Acceptance**: elasti7 equals the Professional in every variable;
  `validation-suite/test-2026/elasti_k0_index1`, `elasti_k0_nopoisson1`,
  `elasti_k0_hardsoil1`, `hardsoil_gammap_initial_index1` pass (rc=1 on
  the pre-fix binary); 9/9 bicg-stop probes matched the Professional
  with `47b6fda` (5/9 before; 6/9 with the C13 combined precedence);
  validation-suite, sfnet and test-2026 `.dbs` identical to the pre-fix
  binary apart from the 4 new tests.
- **Evidence**: `manual-developer/group_materi_elasti_k0.md`,
  `solve_iterative_bicg.md`, `AUDIT-ALL-VARIABLES-2026.md` §5.3. Found on
  the way: C11, C12.

### R9. `_direct_normal_automatic` inert in 2D — `element_normal` (2026-09-30)

- **Corpus**: audit cluster K04, Pro `other/tension_direct1`
  (`group_materi_plasti_tension_direct_normal_automatic`).
- **Was**: `materi()` took the "automatic" plane normal as the cross
  product of two element edges: (0,0,+-1) in 2D, a direction with no
  stress, so the cut-off never acted (`tension_direct1`: GNU elastic,
  `disy` 0.42 at the middle nodes, `sigyy` 0.667; Pro `disy` 0, all
  stresses 0). The loop also read `NODE` coordinate 2 of 2D nodes (out of
  bounds). The GNU had no `element_normal` record (keyword gap).
- **Resolution**: new generated record `element_normal` (manual 6.445)
  with the rule measured on the Professional (boundary side = side not
  shared with another isoparametric element; node normal = normalized sum
  of the consistent side normals; element normal = normalized sum of its
  node normals; regenerated after mesh changes only), computed in
  `iteration_start()` before the parallel element loop and read by
  `materi()` (commit pending).
- **Acceptance**: `tension_direct1` equals the Professional in every
  variable except `eptyy` at the middle nodes (0.667 vs 0.5, nodal strain
  recovery, audit K11); element_normal equal to the Professional to print
  precision on ~30 probe meshes; 5 new `validation-suite/test-2026/
  element_normal*` inputs pass on the Professional and the GNU (the
  pre-fix binary rejects `-element_normal`; without those targets it
  fails `disy`); validation-suite 233 PASS, sfnet 187 PASS / 10 RUNFAIL
  and test-2026 23/23 unchanged (28/28 with the new inputs), all
  `.dbs` identical to the pre-fix binary except `materi_direct_auto`
  (single hex8: new zero `element_normal` record, results changed at
  round-off level only, 2.8e-14).
- **Evidence**: `manual-developer/element_normal.md`. Residuals: C14.

### R10. Default material memory: `-updated` instead of the Professional `-updated_linear` (old C16, 2026-10-04)

- **Was**: with no `group_materi_memory` record the GNU used `-updated`
  (hard-coded at five places), the Professional behaves as
  `-updated_linear`: single quad4 simple shear gamma 1, GNU
  0.2311 / 0.4207 / -0.2286 vs Pro 0 / 0.5 / 0 (sxx / sxy / syy); the
  2-quad4 column of C14 sheared by 1 was nonlinear in the GNU only.
- **Resolution**: `materi_memory_default()` (general.cc) gives
  `-updated_linear`, or `-updated` with `control_materi_updated_apply
  -yes` at the current timestep (manual 6.152); assigned before every
  memory read (materi, set_deften_etc, stress, elem, tendon); the
  reference-geometry gradient stays limited to an explicit
  `-updated_linear` (`d8117aa`).
- **Acceptance**: `validation-suite/test-2026/materi_memory_default_shear1`
  (= Pro; rc=1 on the pre-fix binary), `materi_memory_default_stretch1`
  (= Pro 0.695653), `materi_memory_default_updated_apply1` (manual
  semantics, see C21); validation-suite 233/1, test-2026, sfnet 187
  unchanged; Pro `other` mohr_coul_direct6/8 now pass, `hypo12` becomes
  a marginal miss (C22).
- **Evidence**: `manual-developer/group_materi_memory_default.md`,
  `control_materi_updated_apply.md`. Residuals: C18-C22.

---

## B. sfnet 197 — the 9 RUNFAIL (all out-of-scope)

### B1. `examp6` — contact + adaptive remesh node-numbering regression — RESOLVED 2026-12-08

- **Resolution (2026-12-08)**: re-measured on the current build, the
  symptom had changed (8321 nodes, node 259 x 0.1875): the contact against
  the circle never acted, the residue was zero everywhere and
  `control_mesh_refine_locally` refined every element. Cause: `248ce83`
  made `-fixed_in_space` the default mesh and the geometry-target branch of
  `parallel_contact` tested the stored node coordinates, which never move.
  Fix: the branch tests the material position (`geometry()` `coord_given`,
  node + displacement + `vel*dtime`, every iteration on a fixed mesh).
  examp6 rc 0; test `contact_target_geometry_fixed_mesh1` = Professional
  02-08-2026. The analysis below is historical.


- **Corpus**: sfnet 197.
- **Symptom**: target `node 259 x = 0.51 ±0.02`; GNU-current `0.609375`
  (299 nodes). The reference GNU 2014 and the repo's first modern build give
  `0.5078125` (274 nodes, rc=0).
- **Root cause**: regression from the `ELEMENT_DOF` stress/history slot fix
  `8f16dc0` (2026-08-29), compounded by the `inertia_apply` default
  `0560dcf`. `8f16dc0` changed the remembered integration-point stress ranges
  and the constitutive write index for `nder>1`; examp6 uses `derivatives`
  (2D ⇒ `nder=4`), so the mapped material state across the local
  refinement/restart changed, which changed the equation residue and therefore
  which elements the residue-driven `control_mesh_refine_locally` selected.
  The target coordinate still exists in the mesh, but at node 274 (default) /
  262 (`inertia_apply -yes`).
- **Evidence**: `DIAG-CONTACT-REFINEMENT.md` §1; bisect first-bad `8f16dc0`.
- **Severity**: **MEDIUM** — the target is tied to a solver-sensitive
  adaptive-remesh numbering; the physics path is a correct fix and reverting it
  would regress the `gforce7/10/13` and `qsri3d` family.
- **Proposed fix**: recalibrate the target to the corrected remesh numbering,
  or a dedicated adaptive-remesh work unit that makes the node numbering
  residue-stable. No minimal source fix exists.
- **Effort**: **cheap** (target) / **large** (adaptive-remesh work unit).

### B2. `examp14` — stale target + honest-solver runtime (see C221, 2026-12-22)

- **Corpus**: sfnet 197.
- **Symptom**: 45 s timeout; with a 120 s budget the value is `9.71887788387`
  (current) / `9.61289226266` (2014), while the stored target is `15.131 ±1`
  (no GNU build reaches it, difference >50%). Runtime 47.6 s vs the 45 s slot.
- **Root cause**: the stored target is the original 2000-08-21 value and
  matches no available binary (the Professional tree has no `examp14.dat` and
  rejects the GNU `options_mesh` dialect). The extra runtime is the honest
  Bi-CG converging to machine zero (80 iterations, error 9.9e-17) instead of
  the removed 2014 stagnation exit (8 iterations, error 9.4e-13).
- **Evidence**: [CORPUS-SOLVER-TIMEOUT.md](archive/CORPUS-SOLVER-TIMEOUT.md) §2, §6.1.
- **Severity**: **LOW** — a reference/target mismatch, not a fixable source
  defect.
- **Proposed fix**: recalibrate the target to the honest GNU value and extend
  the corpus timeout for this test (harness budget), or drop it from the
  regression set.
- **Effort**: **cheap**.

### B3. `examp17` — stale target (contact + p-refinement) — CLOSED 2026-12-22 (stale external target)

- **Corpus**: sfnet 197.
- **Symptom**: target `post_point_dof 0 -sigyy = -20506 ±100`; GNU-current
  `-21103.3`, GNU 2014 `-21330.5`.
- **Root cause**: the stored target is met by no available binary. The
  Professional cannot run the corpus file (GNU dialect); its own equivalent
  `test/validation/validation_10.dat` uses a different model and a 100×
  looser target (`-20538.3 ±1e4`), giving `-21031.0` (no p) / `-20699.7`
  (with p).
- **Evidence**: `DIAG-CONTACT-REFINEMENT.md` §2.
- **Severity**: **LOW** — stale target, not a source defect.
- **Proposed fix**: align the input/target with the Professional
  `validation_10` semantics (a separate convergence work unit), or recalibrate
  to the honest GNU value.
- **Effort**: **medium**.
- **Re-check (2026-12-22)**: GNU master `31cf9b31` gives sigyy `-33405.2`
  on the corpus file (`-updated_without_rotation`, the same as the pre-C209
  binary `5d2d71e`); the September `-21103.3` predates the alignment of
  the `-updated` path with the Professional. Professional 02-08-2026 on
  omen, Professional dialect (`bounda_dof`, `contact_target_geometry`,
  `-size_dev`; the Professional has no `-updated_without_rotation` or
  `geometry_set`), the same mesh (289 nodes):
  - `-updated`, refinement on `geometry_circle 0`: GNU `-33152.9`,
    Professional `-33152.9`;
  - `-updated`, refinement without geometry restriction: GNU `-39228.2`,
    Professional `-39228.2`;
  - `-total_linear` + `materi_displacement` (`validation_10` model): GNU
    `-20699.7` with the p-refinement, `-21031.0` without = the Professional
    values of `DIAG-CONTACT-REFINEMENT.md` §2.
  No binary meets `-20506 ±100` (pre-2014 target; the Professional's own
  `validation_10` uses `±1e4`). The `contact_target_geometry` index-0 side
  finding of the diagnosis no longer applies (`contact.cc` loops the indices).
  Probes in `.ai/b3` (not committed).
- **Decision** (owner, 2026-12-22): "si, cerralo sin cambios". Closed with no
  code or input change: the corpus file lives only in
  `external-downloads/sfnet` (not tracked).

### B4. `examp24` — O(N²) mesh mapping makes the test intrinsically long — RESOLVED (2026-12-10)

- **Corpus**: sfnet 197.
- **Symptom**: 45 s timeout; 150 `control_repeat` remesh+step cycles. One
  cycle is 16.09 s (current) / 7.79 s (2014); 150 cycles ≈ 40 min / 20 min.
- **Root cause**: the dominant cost is the mesh-to-mesh **mapping**
  (`new_mesh_version` → `parallel_map_element/node` → `point_el` →
  `tetrahedron_volume` → `matrix_ab`), a brute-force O(N_new × N_old)
  point-in-element scan. Instrumented: 29,065,922 `point_el` calls per cycle,
  0.08% found; `matrix_ab` is 51.4% of sampled runtime. `map.cc` is
  byte-identical to the 2014 reference, so the O(N²) is inherited, not a
  regression.
- **Evidence**: [CORPUS-SOLVER-TIMEOUT.md](archive/CORPUS-SOLVER-TIMEOUT.md) §2, §6.2.
- **Severity**: **LOW** — a performance limitation with no target; no minimal
  source fix.
- **Proposed fix**: a spatial index / bounding-box pre-filter in the mapping
  path. Even then the test remains ~20 min, so the corpus slot must also
  change.
- **Effort**: **large**.
- **Resolved (2026-12-10):** bounding-sphere prefilter of `point_el()` in
  the mapping (`map.cc` old-mesh cache) and in the element-target contact
  search (`contact.cc`), which had become the larger cost (38.9 M
  `point_el()` calls per 3 cycles, gprof). Bit-identical results (examp9,
  ho_mech3, examp24 and the 30 validation inputs with contact or
  `control_mesh_new_mesh`, differential runs against the HEAD binary).
  Full examp24 (150 cycles): 508 s -> 78 s. It still exceeds the 45 s
  corpus budget; the corpus slot (OUT-OF-SCOPE in
  [CORPUS-SOLVER-TIMEOUT.md](archive/CORPUS-SOLVER-TIMEOUT.md)) is unchanged. Docs
  [point_search_prefilter](manual-user/point_search_prefilter.md).

### B5. `ho_mech2` — stale p-refinement instability input/target — CLOSED 2026-12-22 (malformed external target, GNU = Professional)

- **Corpus**: sfnet 197.
- **Symptom**: target `vely = -641`; GNU-current `-1238`.
- **Root cause**: stale input/target. The Professional's own copy
  (`test/other/tensile_instability.dat`) uses `-updated_linear` + a different
  timestep control and a different target (`-1975`). The 2014 GNU aborts
  (`number_of_intagration_points at least 9`); the direct solver also gives
  `-1238`. No binary reaches `-641`.
- **Evidence**: [CORPUS-PARSE-INIT-EXAMP2.md](archive/CORPUS-PARSE-INIT-EXAMP2.md).
- **Severity**: **LOW**.
- **Proposed fix**: align the input/target with the Professional's
  `tensile_instability.dat` variant.
- **Effort**: **medium**.
- **Re-check (2026-12-22)**: the target is malformed in both copies.
  `target_item 1 -post_node 1 -vely` reads the integer DEFINITION record
  `post_node 1 -node_rhside -sum -geometry_line 3` at the vely position (1),
  i.e. the stored keyword `-sum`, not a force (`miscel.cc` target check: the
  data item is `post_node`, `number` = vely slot, `db_type` INTEGER): GNU
  reports "The actual value is -1403." for both inputs; neither `-641`
  (sfnet) nor `-1975` (the Professional's `test/other/tensile_instability.dat`,
  the Professional returns rc 0 on a missed target) is a physical value. The
  physical result, the upper-edge resultant `post_node_result 1` vely at
  t = 1: GNU master `eb978ad0` `-589.395` (sfnet input and the Professional's
  input alike), Professional 02-08-2026 `-589.346` (0.008 % apart).
  Probe in `.ai/b5` (not committed).
- **Decision** (owner, 2026-12-22): "si" (close without changes). Closed with
  no code or input change: the corpus file lives only in
  `external-downloads/sfnet` (not tracked).

### B6. `ho_mech3` — model divergence present in the reference GNU — CLOSED (2026-12-11)

- **Corpus**: sfnet 197.
- **Symptom**: 45 s timeout; the run diverges (`post_node_result 1 -vely` ≈
  1e15 vs target 22000).
- **Root cause**: both GNU builds diverge in the same `so.cc` guard
  (`EPS_SOL 1e15`) inside `hyperelasticity`/`plasti_rule`. The 40-cycle model
  is unstable in both; the target is transiently reached at 2-5 cycles. The
  Professional cannot run the model (rejects `bounda_unknown`; no
  `control_mesh_new_mesh` test in its tree).
- **Evidence**: [CORPUS-SOLVER-TIMEOUT.md](archive/CORPUS-SOLVER-TIMEOUT.md) §2, §6.3.
- **Severity**: **LOW** — model/numerics limit, not a GNU regression.
- **Proposed fix**: none minimal; a stabilisation/model fix would be a
  dedicated work unit.
- **Effort**: **large**.
- **Narrowed (2026-12-10):** the Professional 02-08-2026 has no
  `control_mesh_new_mesh` ("I don't know what to do with"), so the remeshed
  model has no reference and stays OUT-OF-SCOPE. Without the remesh record
  both programs run the 40 cycles (t = 41); summed object force `vely`
  168910 (GNU) vs 167318 (Professional), 0.95 %. Two causes found and
  split: C180 (`control_repeat` re-entry did not reset the start
  velocities; resolved) and C181 (the Professional flow-rule derivative
  step, resolved 2026-12-11). With both, a 4x4 cut of the model equals the Professional
  to 1e-11 (probes `b6/m4`).
- **Closed (2026-12-11):** the full model without `control_mesh_new_mesh`
  (Professional dialect, probe `b6/full2`) now equals the Professional
  02-08-2026: object force `vely` 167317.895177 / 167317.8951769, every
  `node_dof` to round-off (velocities 4e-11, strains 3e-12, stresses
  1e-7 on 2.7e4). The remeshed model has no Professional reference
  (`control_mesh_new_mesh` is a GNU record, DIVERGENCES NEW-MESH-GNU,
  class C); the sfnet target 22000 is stale (no program reaches it). Side
  finding filed as C182 (strain slots of `node_rhside`).

### B7. `ho_mech4` — missing `materi_strain_plasti`; stale input/target — CLOSED 2026-12-22 (stale external input, GNU = Professional; follow_material residual moved to C222)

- **Corpus**: sfnet 197.
- **Symptom**: target `kap = 0.0747218`; GNU-current `kap=0` (init abort);
  with the missing record added, `kap=0.06274`.
- **Root cause**: the initia declares `materi_strain_total` but not the
  `materi_strain_plasti` required by `group_materi_plasti_vonmises` (manual
  Pro 6.750). The Professional's own copy (`test/other/cylinder_buckle.dat`)
  declares it and uses a different mesh + target (`node_dof 1010 -velx =
  0.0118`). The sfnet target is not the Professional's target.
- **Evidence**: [CORPUS-PARSE-INIT-EXAMP2.md](archive/CORPUS-PARSE-INIT-EXAMP2.md).
- **Severity**: **LOW** — stale input/target.
- **Proposed fix**: align the input/target with the Professional's
  `cylinder_buckle.dat`.
- **Effort**: **medium**.
- **Re-check (2026-12-22)**: GNU master `a0741a31` on the sfnet file:
  rc 1, "materi_strain_plasti should be initialized." With
  `materi_strain_plasti` added the sfnet target is met (post_point 1 kap
  `0.0698125`, target `0.0747218 ±0.01`, rc 0). The same input in the
  Professional dialect (`bounda_dof`, `condif_convection_edge_normal`), mesh
  fixed in space, Professional 02-08-2026: kap `0.0698130`, temperature
  `1879.984` (GNU `1879.986`). The Professional's own `cylinder_buckle.dat`
  without `mesh -follow_material`: node 1010 velx `0.00881892` and
  temperature `1879.8535` in both. With `mesh -follow_material` (the
  Professional file as is) GNU `0.011690` vs Professional `0.011792` (GNU
  misses its target `0.0118 ±1e-4`): that residual is C222. Probes in
  `.ai/b7` (not committed).
- **Decision** (owner, 2026-12-22): "si, cerralo y abrí C222". Closed with
  no code or input change: the corpus file lives only in
  `external-downloads/sfnet` (not tracked).

### B8. `petsc1` — PETSc not a build option in this environment — DECIDED (not built, 2026-12-11)

- **Corpus**: sfnet 197.
- **Symptom**: `Error: set PETSC_USE to 1 in tnpetsc.h`.
- **Root cause**: `tnpetsc.h` defines `PETSC_USE 0`; `so_petsc.c` is entirely
  inside `#if PETSC_USE`; no PETSc headers/libraries are installed and the
  Professional 02-08-2026 tree ships no `tnpetsc.h` either.
- **Evidence**: [CORPUS-SOLVER-TIMEOUT.md](archive/CORPUS-SOLVER-TIMEOUT.md) §3, §6.4.
- **Severity**: **LOW** — build infrastructure, not a source defect.
- **Proposed fix**: install MPI+PETSc and wire the build (note: enabling PETSc
  forces SuperLU off, `so.cc:220-221`, losing the direct solver used by the
  interface/patch tests). Cost >> benefit for one 3-node 1-D heat test.
- **Effort**: **large**.
- **Decision (owner, 2026-12-11)**: not built. The Professional 02-08-2026
  has no PETSc (its binary knows only `-matrix_iterative_bicg` and
  `-matrix_pardiso`; it rejects `petsc1` even in its own dialect). Feature
  discard in SEGUIMIENTO, DIVERGENCES SOLVER-PETSC (class C), note in
  the `solver` manuals.

### B9. `taylor3` — stale input + model/solver regression — CLOSED 2026-12-22 (stale external input, no solver regression)

- **Corpus**: sfnet 197.
- **Symptom**: target `kap = 2.58442`; GNU-current stalls at the minimal
  timestep (`kap=0`); GNU 2014 gives `2.56391` (fails).
- **Root cause**: stale input/target. The Professional's own copy uses
  `inertia_apply`, `mesh -follow_material`, `group_materi_memory -updated`, a
  3-value timestep control and `_stop -no`; the Professional rejects the GNU
  input (`options_stabilization`). No binary reaches the target.
- **Evidence**: [CORPUS-PARSE-INIT-EXAMP2.md](archive/CORPUS-PARSE-INIT-EXAMP2.md).
- **Severity**: **LOW**.
- **Proposed fix**: align the input with the Professional's variant, then
  re-evaluate the residual as a solver/model work unit.
- **Effort**: **medium**.
- **Re-check (2026-12-22)**: there is no solver regression. The sfnet input
  declares no `inertia_apply`; since the GNU follows the Professional default
  `inertia_apply -no` (manual 6.785, `manual-user/inertia_apply.md`) the bar
  is quasi-static: the initial velocity -227 m/s is gone after the first step
  (velocities ~1e-11), the automatic timestep falls to the minimum at
  t = 4.58e-5 and kap stays 0. The Professional's own copy
  (`test/other/taylor3.dat`: `inertia_apply -yes`, `mesh -follow_material`,
  `-updated`, `control_timestep_iterations_automatic 5 1.e-3 1.e-9 1.e-6`,
  `_stop -no`, target `2.62076 ±0.2`) at t = 8e-5, node 1: GNU master
  `71f55432` kap `2.50959`, sigxx `2.1745e8`, rc 0 (49 s); Professional
  02-08-2026 kap `2.51096`, sigxx `2.1763e8`, rc 0 (0.05 % apart).
  Probe in `.ai/b9` (not committed).
- **Decision** (owner, 2026-12-22): "si, cerralo sin cambios". Closed with no
  code or input change: the corpus file lives only in
  `external-downloads/sfnet` (not tracked).

### B10. sfnet targets calibrated on the legacy `convection_apply` default -yes (K03, 2026-10-06) — CLOSED 2026-12-22 (stale external targets)

- **Corpus**: sfnet 197 (external, not edited). Since K03 the GNU default
  `convection_apply` is `-no` (manual Professional 6.395 and the
  Professional 02-08-2026). Five inputs without the record relied on the
  legacy GNU default `-yes` and now miss their targets (sfnet 187/10 ->
  182/15):

  | test | target | GNU old (-yes) | GNU new (-no) | Professional |
  |---|---|---|---|---|
  | `condif2` | node 2 temp 1 +/- 0.02 | 1 | 0.5 | 0.5 |
  | `condif3` | node 2 temp 1 +/- 0.02 | 1 | 0.5 | 0.5 |
  | `examp1` | post-point velx -0.041 +/- 0.1 | -0.04873 | 0.1391 | 0.1391 |
  | `incnav5` | post-point velx 0.389082 +/- 0.01 | 0.3891 | 0.4919 | 0.4919 |
  | `strconv1` | node 5 sigxx 1 +/- 0.01 | 1 | 0 | RUNFAIL (pardiso error) |

- **Root cause**: stale targets (input dialect), not a GNU defect: the
  new values equal the Professional on the same (converted) input.
- **Proposed fix**: none in the GNU; a versioned copy of these inputs
  would need an explicit `convection_apply -yes` to keep testing the
  convection.
- **Closed 2026-12-22** (owner: "si, cerralos sin cambios"): stale targets of the
  external sfnet corpus (`external-downloads/sfnet`, gitignored, not
  edited). The current GNU values equal the Professional where it runs the
  input, otherwise the manual; the new defaults are pinned by the
  validation-suite tests of K03, K04, F3 and F4 T6a. No code or input
  change.
- **Severity**: **LOW**. **Effort**: **cheap**.

### B11. sfnet `incnav3` target predates the `expansion_volume` inertia density (K04, 2026-10-06) — CLOSED 2026-12-22 (stale external targets)

- **Corpus**: sfnet 197 (external, not edited). Since F1 T3 the GNU uses
  rho = rho0*(1 - beta*T) of `group_materi_expansion_volume` in the
  momentum inertia too (Professional 02-08-2026; its own `incnav3` states
  "the density gets value rho = initial_rho*{1-expansion*T} = 0.5 ... the
  total rate is -5"). The legacy sfnet copy keeps the old comment and
  target `tvely` -2.5 +/- 0.01: GNU old -2.4976, GNU new -4.9904, the
  Professional on the converted sfnet input -4.9904 (sfnet 181/16 ->
  180/17 with the audit runner).
- **Root cause**: stale target, not a GNU defect.
- **Proposed fix**: none in the GNU.
- **Closed 2026-12-22** (owner: "si, cerralos sin cambios"): stale targets of the
  external sfnet corpus (`external-downloads/sfnet`, gitignored, not
  edited). The current GNU values equal the Professional where it runs the
  input, otherwise the manual; the new defaults are pinned by the
  validation-suite tests of K03, K04, F3 and F4 T6a. No code or input
  change.
- **Severity**: **LOW**. **Effort**: **cheap**.

### B13. sfnet targets calibrated on the old GNU mesh/memory defaults (F3, 2026-10-07) — CLOSED 2026-12-22 (stale external targets)

- **Corpus**: sfnet 197 (external, not edited). Since F3 the default mesh
  is `-fixed_in_space` (manual 6.806) and the default memory with
  `materi_displacement` is `-total_linear` (manual 6.797), as the
  Professional. Eight inputs without a `mesh` record relied on the legacy
  GNU moving mesh (`-follow_material`) and now miss their targets (sfnet
  exit-code pass 180/181 -> 173):

  | test | target | GNU old | GNU new | Professional 02-08-2026 |
  |---|---|---|---|---|
  | `axisym3` (`-updated`) | node 2 velx -1e-3 +/- 1e-4 | -0.000999951 | -0.00999896 (-0.000999951 again since C173 `a5d6f80`, 2026-12-08) | does not run the sfnet input (contact target record) |
  | `axisym4` (`-updated`) | node 2 velx -1e-3 | -0.000999986 | -0.00199997 (-0.000999986 again since C173 `a5d6f80`, 2026-12-08) | does not run the sfnet input |
  | `contac1` | node 2 x 1.01 +/- 1e-3 | 1.01 | 0.99 | does not run the sfnet input (contact target record) |
  | `contac2` | node 2 x 1 | 1 | 0.99 | 0.99 (= GNU new) |
  | `examp12` (`-updated`) | post-point sigxy -1.13905e-4 | -1.18897e-4 | -6.80231e-4 | does not run the sfnet input |
  | `temp4` (`-empty` group, condif) | node 1 xtemp 0.5 | 0.5 | 1 (0 since 2026-11-28) | 0 (= GNU, F3-CONDIF closed 2026-11-28) |
  | `temp5` (`materi_displacement`, condif) | node 1 xtemp 0.5 | 0.5 | 1 (0 since 2026-11-28) | 0 (same) |
  | `visc_pl2` (`-updated_without_rotation`) | node 1 sigxx 1.66666 | 1.66666 | 2 | does not run the sfnet input (parse error) |
  | `contac3` (added 2026-12-08, B1) | node 4 sigxy -0.001 +/- 5e-4 | -0.000986 (fixed mesh, contact on the unmoved node) | +0.0019 (contact on the material position since B1; `-follow_material` -0.0010) | no contact (C172) |

- **Root cause**: stale targets of the external corpus (they encode the
  legacy GNU `-follow_material` default); not a GNU defect, except the
  `temp4/5` condif difference, closed 2026-11-28 (F3-CONDIF: the GNU now
  gives xtemp 0 with the `-empty` group, as the Professional; the moving-mesh
  derivative lag of the Professional is DIVERGENCES DERIV-MESH-LAG, class D).
- **Proposed fix**: none in the GNU; a versioned copy would need an
  explicit `mesh -follow_material ...` record.
- **Closed 2026-12-22** (owner: "si, cerralos sin cambios"): stale targets of the
  external sfnet corpus (`external-downloads/sfnet`, gitignored, not
  edited). The current GNU values equal the Professional where it runs the
  input, otherwise the manual; the new defaults are pinned by the
  validation-suite tests of K03, K04, F3 and F4 T6a. No code or input
  change.
- **Severity**: **LOW**. **Effort**: **cheap**.

---

## C. Additional residuals

### B12. validation-suite `node_force_inertia` target calibrated on the reversed `node_force` sign (C28, 2026-10-06) — RESOLVED 2026-10-06

- **Corpus**: validation-suite test-2014 (run by `build_safe.sh`). Its
  `node_inertia 3` target -19.83 +/- 0.2 was calibrated when the GNU
  applied `node_force` in the opposite direction (the -30 force pushed
  node 3 UP: -19.75). Since C28 the force pushes down, adding to the
  gravity of the node mass and of the element: -20.109 (outside the
  tolerance by 0.08). The Professional cannot run the input (`node_mass`
  rejected, `node_inertia` wants one value per dof).
- **Root cause**: stale target, not a GNU defect.
- **Proposed fix**: target -20.11 +/- 0.2 (one line in
  `validation-suite/test-2014/node_force_inertia.dat`).
- **Resolution** (project owner go-ahead, 2026-10-06): target retargeted
  to -20.11 +/- 0.2 with a comment in the input, together with the C28
  fix on `dev/f1-cheap-bugs` (F1 T6).
- **Severity**: **LOW**. **Effort**: **cheap**.

### B14. sfnet targets calibrated on the old GNU `-size_tot`/`-size_dev` (F4 T6a, 2026-10-11) — CLOSED 2026-12-22 (stale external targets)

- **Corpus**: sfnet 197 (external, not edited). Since F4 T6a `-size_tot`
  and `-size_dev` are sqrt(A:A) / sqrt(B:B) as the manual (post_calcul)
  and the Professional; the GNU used sqrt(0.5 ...). Four sfnet inputs
  have targets calibrated on the old value and now exit 1:
  `calcul1`, `calcul2` (sizes 0.707 / 0.577; the Professional's own
  `calcul1` targets 1 / 0.816497), `ctvmis2` (`-sizedev` 0.11547; the
  Professional's own `ctvmis2` targets 0.163299 = 0.11547 sqrt(2), which
  the GNU now meets: Pro `other` ctvmis2 exit 1 -> 0) and `examp18`
  (`post_point_dof_calcul` 6.07489e7; GNU node values 1.514e8 ->
  2.142e8, ratio sqrt(2)). Other size values change by sqrt(2) with no
  exit-code change (`examp3`, `examp10`, `examp14`, `examp17`,
  `examp23`).
- **Proposed fix**: retarget the four inputs (x sqrt(2)) when the sfnet
  corpus is next edited.
- **Closed 2026-12-22** (owner: "si, cerralos sin cambios"): stale targets of the
  external sfnet corpus (`external-downloads/sfnet`, gitignored, not
  edited). The current GNU values equal the Professional where it runs the
  input, otherwise the manual; the new defaults are pinned by the
  validation-suite tests of K03, K04, F3 and F4 T6a. No code or input
  change.
- **Severity**: LOW. **Effort**: cheap.

### B15. sfnet `truss2`/`truss3` targets calibrated on the legacy GNU truss memory default (F4 T6d, 2026-10-11) — RESOLVED 2026-10-11

- **Corpus**: sfnet 197 (external, not edited). Both inputs have no
  `group_truss_memory` record and target a reaction (0.1, 0.1) that only a
  geometrically nonlinear truss gives. Since F4 T6d the default is the
  Professional one (`-updated_linear` without, `-total_linear` with
  `materi_displacement`): GNU reaction (0.1, 0), exit 0 -> 1. The
  Professional 02-08-2026 runs the same inputs (dialect-translated) to
  (0.1, 0) too; its own `other/truss2`/`truss3` add `group_truss_memory
  0 -updated` (and `truss3` replaces `materi_displacement` by
  `materi_velocity_integrated`).
- **Proposed fix**: adapt both inputs as the Professional copies when the
  sfnet corpus is next edited.
- **Status**: **RESOLVED 2026-10-11 (`94b0254`)**: both local and omen
  sfnet copies now declare `group_truss_memory 0 -updated` (`truss3` also
  uses `materi_velocity_integrated`), as the Professional copies; GNU and
  the Professional give the original target (0.1, 0.1), exit 0.
- **Severity**: LOW. **Effort**: cheap.

### B16. sfnet `examp3` target calibrated on the nodal-kappa defect (F4 T6f WU2, 2026-10-12) — RESOLVED 2026-10-12

- **Corpus**: sfnet 197 (external). `examp3` (2014 ancestor of the
  Professional `validation_3`) targets `post_node_result 1 -vely` -124.8
  ±1, a 2014 GNU value that encoded the nodal-kappa defect (hardening
  read the h-lumped nodal kappa back at the points). With the
  integration-point kappa of F4 T6f WU2 GNU gives -126.431 (exit 0 -> 1);
  the Professional 02-08-2026 on the translated input gives -126.374.
- **Status**: **RESOLVED 2026-10-12** (owner decision): local and omen
  sfnet copies recalibrated to -126.374 ±1 with a dated header comment
  ([CORPUS-STALE-TARGETS](archive/CORPUS-STALE-TARGETS.md) §8); GNU exit 0.
- **Severity**: LOW. **Effort**: cheap.

### C1. `pruebavel` — dead/malformed test (the 1 PARSE) — CLOSED (won't fix, 2026-12-20)

- **Corpus**: sfnet 197.
- **Symptom**: unknown-record error (`group_condif_flow 0 -velx -vely` uses
  dof names; manual Pro 6.600 is numeric `beta1 beta2 beta3`). The
  validation-suite copy is 0 bytes.
- **Root cause**: a dead/malformed test. GNU, GNU 2014 and the Professional all
  reject the record; no dof-name variant is documented.
- **Evidence**: [CORPUS-PARSE-INIT-EXAMP2.md](archive/CORPUS-PARSE-INIT-EXAMP2.md).
- **Severity**: **LOW** — test artifact.
- **Proposed fix**: none; keep it classified as `PARSE` (it is not a
  regression). Optionally remove it from the regression set.
- **Effort**: **cheap**.
- **Closed 2026-12-20** (owner agreed): won't fix. The test is broken in
  every program (GNU, GNU 2014, Professional reject the record), so there
  is nothing to converge; it stays classified `PARSE` in the corpus.

### C2. `groundflow_interface` — `gvelx` sign convention residual — RESOLVED 2026-11-28 (= Professional, owner decision 2026-11-28)

- **Resolved (2026-11-28, class B triage round 3)**: re-measured against the Professional 02-08-2026 with the input in modern syntax (`post_calcul -groundflow_pressure -total_pressure` is required by the Professional). Both programs give gvelx = gvely = 0 at every node (dry-zone rule of `groundflow_total_pressure_limit`, default 0, F4 T1) and the same pressures (node 5 1.999998000394, node 6 3.9596e-4); with the limit 1.e10 both give gvelx -1.99960204e-6 (sign of the manual 8.2). The old residual compared an older GNU with an archived dump of another Professional version. No code change; tests `groundflow_interface_velocity1` and `_velocity2` (a wrong target gives rc 1).

- **History**:

- **Corpus**: validation-suite 233 (the test itself now PASSes on pressure).
- **Symptom**: the `gvelx` dof sign differs from the archived Professional dump
  (`-1.9996159999e-06` vs `+1.99960004065e-06`); the pressure field is
  identical and matches the archive to 5.4e-8.
- **Root cause**: not established. The pressure target is met; the residual is
  a velocity-sign convention issue unrelated to the pressure and to the
  reconstruction. (The main groundflow velocity sign fix `0838457` is
  separate and closed.)
- **Evidence**: [CORPUS-RECONSTRUCTION.md](archive/CORPUS-RECONSTRUCTION.md) fifth pass.
- **Severity**: **LOW** — no target depends on it.
- **Proposed fix**: investigate the sign convention of `groundflow_velocity`
  in the interface-coupled path against the Professional dump.
- **Effort**: **medium**.

### C3. `gforce10` — 3D section face/arm sign limitation — RESOLVED 2026-10-11 (F4 T6a: sign; square-face tie class A C3)

- **Corpus**: sfnet 197 (target recalibrated to the honest GNU value).
- **Symptom**: `node_dof_calcul 5` value 9 (`mom1y_sig`): GNU returns `+5000`
  where the Professional `force10.dat` returns `-5000`; the magnitudes and
  `nory = -12.34` agree.
- **Root cause**: the GNU 3D section post-processing has a face/arm sign
  issue. Documented in `DIAG-SOLVE-MIXTO.md` §13.4 ("a remaining 3D face/arm
  issue of the section post-processing, NOT the scheme; the N is exact"). The
  target was recalibrated to `+5000` so the test guards the honest GNU value.
- **Evidence**: [CORPUS-STALE-TARGETS.md](archive/CORPUS-STALE-TARGETS.md) §3.
- **Severity**: **MEDIUM** — a post-processing correctness divergence a user
  reading section moments would hit.
- **Proposed fix**: correct the 3D section face/arm sign in the section
  post-processing, then restore the Professional-aligned target (`-5000`).
- **Effort**: **medium** (post-processing subsystem).
- **Status (F4 T6a, 2026-10-11)**: the sign is the
  `post_calcul_materi_stress_force_plot_switch` convention and the frame
  needs `post_calcul_materi_stress_force_thickness_switch -yes`; the
  test-2014 `gforce10.dat` had lost both records of the Professional
  `force10.dat`. Restored, target back to `-5000`: GNU node 5 nory
  -12.34, shey -100, mom1y -5000 = Professional exactly. The
  thickness_switch default is `-no` in the manual (6.915: "normally ...
  the shortest element direction"), in the Professional (force10 with
  `-no` = without the record) and in the GNU: no change. Remaining
  difference, OWNER DECISION pending: a SQUARE end face without `-yes`
  (no shortest direction; the manual is silent) - the Professional takes
  a degenerate frame (vector components 0, the moment in the mom2 slot:
  force10 without the switch gives nors -12.34, mom2s 5000, all vectors
  0), the GNU breaks the tie with the reference point (nory -12.34, mom1y
  5000). Owner decision 2026-10-11: the GNU keeps its tie-break
  (deliberate divergence, class A in DIVERGENCES-PROFESSIONAL.md). Closed.
  The sfnet copy of `gforce10` (on omen, not versioned) keeps the
  old input and target.

### C5. `contact_target_geometry` alias only reads index 0 — RESOLVED 2026-10-07 (F2 T3a)

- **Corpus**: not exercised by the corpus (all corpus tests use the GNU name
  `contact_geometry`); it affects the Professional-dialect `validation_10`.
- **Symptom**: the GNU silently drops a `contact_target_geometry 1 ...` record
  (index 1) and returns ~0 for `validation_10`.
- **Root cause**: the alias added in `contact.cc` copies only index 0
  (`db_active_index(CONTACT_TARGET_GEOMETRY, 0, ...)`).
- **Evidence**: `DIAG-CONTACT-REFINEMENT.md` "Side finding".
- **Severity**: **MEDIUM** — silently drops a boundary condition on
  Professional-dialect input.
- **Proposed fix**: move the alias out of the parallel region
  (`parallel_contact` runs through `parallel_sys_routine`; the `PUT` allocates)
  and handle all indices.
- **Effort**: **medium**.
- **Status**: **DONE 2026-10-07 (F2 T3a)**. Broader than first documented
  (audit K05): index 0 aborted with "Data is allocated in a parallel loop"
  (the alias PUT ran inside `parallel_contact`), index > 0 was dropped. Fix:
  read-only `contact_geometry_get()` in `contact.cc` (both names, every
  index, GNU name wins on the same index); no record is created. Tests
  `contact_target_geometry_index1/_index0/_switch1`; validation_10 sigyy
  -21232 (Pro -21031). Element-target contact (`contact_target_element_group`)
  had a second, separate root cause (no mesh boundary): fixed in F2 T3b,
  residuals in C40.

### C6. `iface_gen*` — reconstructed inputs do not exercise interface generation — RESOLVED 2026-10-11 (F4 T6a)

- **Corpus**: validation-suite 233 (`iface_gen`, `iface_gen_method`,
  `iface_gen_geom`, `iface_gen_quad9`).
- **Symptom**: the same drop-list defect that produced R2 turned the
  **generated** interface element(s) into input elements in these four tests as
  well (`iface_gen` element 3, `iface_gen_method` element 3, `iface_gen_geom`
  element 3, `iface_gen_quad9` elements 3 and 4). Their targets are `node_dof`
  values, so they pass either way, but the reconstructed input does not exercise
  the generation feature.
- **Root cause**: `element_geometry` was classified as a run-produced record and
  dropped; the generator's output element was kept as an input element.
- **Evidence**: [CORPUS-STALE-TARGETS.md](archive/CORPUS-STALE-TARGETS.md) §2 "Family note".
- **Severity**: **MEDIUM** — a corpus-coverage gap: a future regression in
  interface generation would not be caught by these tests.
- **Proposed fix**: apply the R2 correction to the four siblings (remove the
  generated input element, restore the input `element_geometry` tags) and confirm
  the targets still pass; five currently-passing tests are touched, so it is a
  separate work unit with a full A/B.
- **Effort**: **cheap**.
- **Status**: **RESOLVED 2026-10-11 (F4 T6a)**: the generated elements
  (`iface_gen`, `iface_gen_method`, `iface_gen_geom`: element 3;
  `iface_gen_quad9`: elements 3 and 4) and their `element_group ... 10`
  records were removed from the inputs; `iface_gen_method` (selection
  `-element_geometry`) got back its input tags `element_geometry 1 20 /
  2 30`. Each run generates the same elements (`element 3 -quad4 2 4 5
  7`, quad9: `3 -quad4 6 9 13 16`, `4 -quad4 3 6 10 13`, `element_group
  3/4 10`), rc 0, targets met. build_safe checks that the input has no
  element 3 and the run produces it.

### C7. Mazars damage: gamma with shear, and damage + early plasticity — RESOLVED 2026-10-12 (deliberate divergence, class A)

- **Corpus**: none (own hex8 / bar probes, `materi_damage_effective_stress.md`).
- **Symptom**: (a) with a compressive `sigxx` and a same-sign `sigxy`/`sigxz`
  the Mazars `dam` differs from the Professional 02-08-2026 (e.g. 0.10809 vs
  0.18752; with the opposite shear sign 0.26351 vs 0.39352); (b) a bar with
  `group_materi_plasti_vonmises` yielding before the damage threshold gives a
  different plastic strain path (`eppxx` 1.879e-4 vs 1.368e-4).
- **Root cause (F4 T6f, 2026-10-12)**: not gamma. The Professional uses a
  non-standard equivalent strain: it accumulates the positive principal
  strains in ascending order as s = 2 s + eps^2 (weights 4, 2, 1 instead
  of 1, 1, 1), eps_eq = sqrt(s) times gamma; this form reproduces 14
  Professional probes to 7e-14. The GNU follows the manual 2.2.5,
  eps_eq = sqrt(sum <eps_i>+^2). (b) is the same defect (the plastic path
  follows from the different damage). Both codes use the same gamma.
- **Resolution**: owner decision 2026-10-12: keep the GNU (manual), class A
  row C7 in `DIVERGENCES-PROFESSIONAL.md`, SEGUIMIENTO "Descarte de
  features". Guard tests (`ae0691b`): test-2026
  `damage_mazars_eq_two_positive1` (hex8 diag(2e-4,-3e-4,1e-4), dam
  0.28610207515; Pro 0.36409) and `damage_mazars_vonmises1` (dam
  0.925372225695, eppxx 1.87863e-4; Pro 0.96946 / 1.368e-4).
- **Note (no fix planned)**: the triaxiality factor gamma is not objective
  in either code: `damage_mazars()` (`damage.cc:84-95`) builds it from the
  xx, xy, xz row of the stress matrix instead of the principal stresses,
  so two reflected states (xx -5e-4, xy -/+5e-4, zz 3e-4) give different
  `dam`. It only matters with a compressive xx combined with xy or xz
  shear. Shared with the Professional, so not a divergence; recorded as a
  latent model issue (owner decision 2026-10-12: note only).

### C8. Default `mesh`: GNU `-follow_material`, Professional `-fixed_in_space` — RESOLVED 2026-10-07 (F3 T2)

- **Resolution**: top.cc default `-FIXED_IN_SPACE` (manual 6.806); tests
  `mesh_default_fixed_in_space1/2` (= Pro). Corpus consequences in B13.

- **Corpus**: none directly; explains the `interac1` `-updated` residual
  (GNU -0.0050117, Pro -0.005) and why the `c945833` reference gradient of
  `-updated_linear` matches the Professional only without a `mesh` record.
- **Symptom**: with `materi_velocity` and no `materi_displacement` the GNU
  moves the nodes with the material by default (`top.cc`, `options_mesh`
  default `-FOLLOW_MATERIAL`); the Professional manual 6.806 says "Default
  each specifier is set to -fixed_in_space", and the Professional keeps the
  nodes in place. 1D bar stretched 50% (dt 0.01): `-updated` Pro 0.5 / GNU
  0.40714 without a mesh record, both 0.40714 with `mesh -follow_material`.
  With `mesh -follow_material` the Professional `-updated_linear` gives the
  current-geometry value 0.40714 while the GNU (reference gradient, `c945833`)
  gives 0.5.
- **Root cause**: different mesh default; the GNU `-updated_linear` reference
  gradient emulates the Professional's fixed mesh for that one memory only.
- **Severity**: **MEDIUM** — any `-updated`/velocity-only model without a
  `mesh` record differs at large strain; an explicit `mesh -follow_material`
  with `-updated_linear` differs too.
- **Proposed fix**: align the default mesh with the Professional (then drop
  the reference-gradient special case of `-updated_linear`); needs a full
  corpus A/B, because many GNU tests rely on the moving mesh.
- **Effort**: **large**.

### C9. `-total_linear` + compressibility: the Professional is time-step dependent — DECIDED 2026-09-29 (class A)

- **Corpus**: none (no corpus test combines them); probe = Pro `interac1` with
  `-total_linear` and `materi_displacement`.
- **Symptom**: analytic sigxx -0.005. Professional 02-08-2026: -0.0075 /
  -0.0099 / -0.009999 for dt 1e-2 / 1e-3 / 1e-4 (the pre-fix GNU gave the
  same digits); the GNU after R6 gives -0.005 for every dt.
- **Root cause**: the Professional appears to keep the legacy
  `tr(new_epe-old_epe)` increment for `-total_linear` (its `-updated_linear`
  gives -0.005 on the same model).
- **Severity**: **LOW** — deliberate divergence; the GNU follows the manual
  (2.2.1: incremental strain = difference of the linear strains) and the
  analytic answer.
- **Proposed fix**: none in the GNU; report to the Professional maintainers.
- **Decision**: divergence accepted by the project owner on 2026-09-29
  (merge `93966ef`); to be investigated further before reporting upstream.
- **Effort**: **cheap**.

### C10. Static pore pressure: the Professional couples it to a post_calcul request — DECIDED 2026-09-29 (class A)

- **Corpus**: Pro `test/other/excavate1` (target node 13 `vely`
  -0.00210987 +- 1e-6).
- **Symptom**: after R7 the GNU gives -0.00253891 (the pre-fix GNU gave
  the target exactly). The Professional gives -0.00253891 too when
  `post_calcul -groundflow_pressure -total_pressure` is added to the input.
- **Root cause**: measured on the Professional 02-08-2026, it applies the
  static pore pressure of `groundflow_phreatic_level_static` to the
  skeleton only when that post_calcul record exists (`-static_pressure`
  does not trigger it). `ground18` without the record: Pro -1745 (no pore
  pressure, wet/dry density still chosen), GNU -1247.5. `excavate1` has
  no such record; its target was produced without the pore pressure.
- **Severity**: **MEDIUM** — one Pro corpus target flips to fail; any
  static-level input without the post_calcul record differs from the
  Professional.
- **Proposed fix**: none by default; the GNU follows the manual (6.574: the
  pore pressures are set to the static pressure; an output request should
  not change the physics). Alternative if exact Pro parity is preferred:
  apply the R7 pore-pressure branch only when that post_calcul record is
  present (one extra check in `groundflow_static_pressure_group()`, for
  the pressure part only).
- **Decision**: divergence accepted by the project owner on 2026-09-29
  (merge `ad3437e`); excavate1 keeps a documented target mismatch.
- **Effort**: **cheap**.

### C11. `control_materi_dynamic` / truss dynamics without `materi_dynamic` diverge from the Professional — RESOLVED 2026-10-11 (F4 T6d)

- **Resolution** (F4 T6d, 2026-10-11): three defects. (1) `so.cc`
  `disp_primary_gate` keyed on the global `materi_dynamic` only and
  excluded `control_materi_dynamic`; now every reader (gate, `solve()`,
  `truss.cc`, `materi.cc`, `elem.cc`) uses `general.cc`
  `materi_dynamic_effective()` (control record at ICONTROL overrules the
  global one, manual 6.141; 1 during the auxiliary f = 1 reassembly), and
  `solve()` no longer PUTs/restores `MATERI_DYNAMIC`. (2) `truss.cc`
  default memory was `-updated`; now `-total_linear` with
  `materi_displacement` (manual 4.12, Pro dynamic3) and `-updated_linear`
  without (Pro probe). (3) the linear branch took `scalar_dabs()` of the
  projected length, wrong for an inverted truss. Results = Pro (node 2
  disx): dynamic3 32.6583 -> 60.44025; only control 0. 6.4477 ->
  0.0958890; global + control 0. 0.0937873 -> 0.0958890; control 0.5
  1.45599 -> 0.932818; no record 1.91225 -> 0.995505; dynamic3
  `-total_linear` -5962.6 -> 60.44025. Tests (test-2026):
  `truss_memory_default_displacement1`, `truss_total_linear_inversion1`,
  `control_materi_dynamic_only1`, `control_materi_dynamic_half1`,
  `truss_dynamic_no_record1`, `truss_memory_default_velocity1`. Residual
  (input errors of the Pro for the memory / materi_displacement
  combinations): C59.

Original report:


- **Corpus**: none; probes = Pro `test/other/dynamic1` (truss, `materi_dynamic
  0.`, control index 10) with extra records (2026-09-29, scratch inputs).
- **Symptom** (node 2 `disx` at t = 100, Pro 02-08-2026 vs GNU):
  `control_materi_dynamic 10 0.` added: Pro 0.0958890 (= dynamic1), GNU
  0.0937873; the same record with index 0: same numbers; only
  `control_materi_dynamic 10 0.` (no global record): Pro 0.0958890, GNU
  6.4477; `control_materi_dynamic 10 0.5`: Pro 0.932818, GNU 0.932764;
  no dynamic record at all (fully implicit): Pro 0.995505, GNU 1.91225
  (with `control_materi_dynamic 10 1.` both give 0.995505).
- **Root cause**: the displacement-primary gate (`so.cc`
  `disp_primary_gate`) keys on the GLOBAL `materi_dynamic` only and sends
  any input with `control_materi_dynamic` at index 0 to the historic path;
  the auxiliary f = 1 reassembly is then overridden by the per-control
  factor read in `truss.cc`/`materi.cc`. The literal index 0 in
  `so.cc:132` is NOT the cause (index 0 and index 10 give identical GNU
  results). The plain implicit truss case (no record) is a separate gap.
- **Severity**: **MEDIUM** — dynamic inputs that use the per-step factor
  or no factor at all differ from the Professional.
- **Proposed fix**: an effective factor per control index (control record
  at ICONTROL, else global) used by the gate, `elem.cc`, `truss.cc` and
  `materi.cc`, with the auxiliary pass protected from the control
  override; then re-verify dynamic1/2/5/8.
- **Effort**: **medium**.
- **Corpus probe** (F2 T2, 2026-10-06): Pro `other/dynamic3` (implicit truss,
  prescribed acceleration, no `materi_dynamic`) is the same gap: node 2
  disx GNU 32.66 vs Pro 60.44 (the target node 1 passes in both).

### C12. bicg "stop" does not abort the GNU run on a singular system — CLOSED 2026-10-17 (superseded, F4 T6f LOW queue)

- **Closure (2026-10-17)**: re-measured on the same probe (elasti7 mesh
  without supports, `solver -matrix_iterative_bicg`): the Professional
  02-08-2026 does NOT stop (rc 0, `.dbs` with displacements ~5e9, no
  message); the GNU since C77 prints `Warning: iterative solver
  breakdown, system solved with the direct SuperLU` and also finishes
  with rc 0 (displacements ~1e10). Both codes leave a singular model
  undetected; no divergence remains, the C77 guarded LU fallback
  replaced the per-iteration breakdown error. Probe
  `scratchpad/lowq/c12/`.

- **Corpus**: none; probe = elasti7 mesh without supports, `solver
  -matrix_iterative_bicg` (2026-09-29, scratch).
- **Symptom**: without `-no` the Professional prints "the BICG solver did
  not converge" and stops without a `.dbs`; the GNU prints the breakdown
  error ("That is not good enough") once per iteration and still finishes
  with rc 0 and a `.dbs` (garbage displacements).
- **Severity**: **LOW** — the error is printed; only the exit status and the
  output differ.
- **Proposed fix**: check the return path of `solve_iterative_bicg()`
  failure in `solve()`/`top.cc` for this breakdown exit.
- **Effort**: **cheap**.

### C13. `control_solver_bicg_stop` at the timestep's index: the Professional ignores it — DECIDED 2026-09-29 (class A)

- **Corpus**: none; probes = elasti7 mesh without supports, `solver
  -matrix_iterative_bicg` (2026-09-29, scratch; same probes as R8).
- **Symptom**: the Professional 02-08-2026 reads only the index-0
  `control_solver_bicg_stop` record, for every timestep; a record with the
  timestep's own non-zero index is ignored (`control_solver_bicg_stop 20
  -no` on a timestep with index 20 still stops). The GNU reads, last one
  wins, `solver_bicg_stop`, the index-0 control record, then the control
  record at the timestep index: 6/9 probes equal the Professional, the 3
  that differ are exactly those with a record at the timestep's non-zero
  index (`20 -no`; `0 -yes, 20 -no`; `0 -no, 20 -yes`).
- **Root cause**: the Professional uses a literal index 0 where the manual
  (6.376) documents a per-timestep index — the same bug class as the
  index-0 `control_materi_elasti_k0` guard fixed in the GNU (R8).
- **Severity**: **LOW** — deliberate divergence; only inputs with a
  non-zero-index `control_solver_bicg_stop` record behave differently, and
  only when the iterative solver fails.
- **Proposed fix**: none in the GNU (the index-0 fallback keeps every
  Professional input that relies on `control_solver_bicg_stop 0 ...`
  unchanged); report to the Professional maintainers.
- **Decision**: divergence accepted by the project owner on 2026-09-29
  (commit pending).
- **Evidence**: `manual-developer/solve_iterative_bicg.md` (3-column
  table), `manual-user/solver.md` (Differences with the Professional
  version).
- **Effort**: **cheap**.

### C14. `element_normal` residual differences with the Professional — CLOSED 2026-11-29 (class D)

- **Symptom**: (1) **RESOLVED** (commit `a8d6452`, 2026-10-01): an
  element whose `element_normal` is zero (interior element, single
  element, middle of a single row) and that uses `_normal_automatic`: the
  Professional aborts with an assertion
  (`!array_null( directions, MDIM*MDIM )`); the GNU now stops with a
  readable input error (it used to apply the full principal-stress
  cut-off). Since 2026-10-03 (commit `b7f3522`) the check is per law: an
  explicit normal of the other law no longer suppresses it
  (`element_normal2d_row_mixed_error1`; Pro: same assertion). (2) quad9/tria6 with curved sides: the
  Professional node normals do not follow the consistent rule (some come
  out axis-aligned); the GNU keeps the rule. (3) the Professional also
  prints `node_normal`, `node_boundary` and `element_boundary`, and
  accepts `global_normal -yes`; the GNU does not. (4) **RESOLVED**
  (commits `d17461e` + `77f9282`, 2026-10-02): the plane direct cut-off
  now follows the Professional rule (separate tension and MC planes,
  tension first with sigy = 0 by default and a principal cap when the
  tension law has no normal, phi_flow return changing only sn and tau),
  reproduced to 4-5 digits on probes c01-c25; the phi_flow factor is a
  deliberate divergence (C15) and the remaining large-strain difference
  of the column is C18 (was C16). Original note: not a normal issue
  but found with it: `mohr_coul_direct 0 0 0` + `_normal_automatic` on the
  upper element of the 2-quad4 column, top sheared by 1 (100
  iterations): both binaries use the normal (0,-1), the shear moves to the
  upper element in both, but the states differ (middle node `disx` GNU
  0.057 vs Pro -0.029; top node `sigxy` 0.036 vs 0, `sigxx` -0.168 vs
  0.043). Pre-fix GNU: `disx` 0.416 (cut-off inert). The plane
  Mohr-Coulomb return (`materi_direct_cutoff`) needs its own comparison;
  no corpus test uses `mohr_coul_direct_normal_automatic`.
- **Evidence**: probes `q_3x3`, `q_row3`, `q9d_2x2`, `t6d_2x2`
  (`manual-developer/element_normal.md`).
- **Proposed fix**: (1) done (input error); (2) none until the
  Professional rule is known; (3) add the records if a user needs them;
  (4) done.
- **Effort**: **cheap**.
- **Resolution (2026-11-29, owner "me parece bien")**: (2) re-measured on one quad9 with a curved top side: the Professional node normal (0.749838, -0.661622) at the corner follows none of the consistent / unit-normal / W_k x nodal-normal rules and differs from its own `node_force_edge_normal` (0.624695, -0.780869); the GNU keeps the consistent rule (class D C14-CURVED-NORMAL). (3) `node_normal` is now printed with `element_normal` (straight probes = Professional to 5e-13; test `node_normal2d_curved1`); `node_boundary` / `element_boundary` with the automatic normal (GNU: only with `mesh_boundary -yes`) and `global_normal` stay on user demand.

### C15. Plane direct cut-off: phi_flow factor M/G instead of the Professional 2 (deliberate divergence) — DECIDED 2026-10-02 (class A)

- **Symptom**: `group_materi_plasti_mohr_coul_direct` with a plane normal
  and `phi_flow != 0`: the Professional 02-08-2026 shifts the normal
  traction by `k (tau - tau_new)` with the constant `k = 2 tan(phi_flow)`;
  the GNU uses `k = (M/G) tan(phi_flow)` (M constrained modulus normal to
  the plane, G shear modulus on it, from the element elastic stiffness).
  Equal at `poisson = 0`. Plane strain, nu 0.25, phi 0.5, c 0, psi 0.3,
  trial sxy 8e-4 / syy -1.2e-3: GNU sxy 7.04154e-4, syy -1.28895e-3;
  Professional 6.92049e-4, -1.26679e-3.
- **Decision**: project owner, 2026-10-02: keep the consistent elastic
  return M/G. Fallback to the Professional constant when no elastic
  stiffness is available (umat).
- **Evidence**: `validation-suite/test-2026/direct_cutoff_plane_phi_flow2.dat`
  (GNU target; the Professional fails it), `_phi_flow1` (nu 0, equal),
  `manual-developer/group_materi_plasti_mohr_coul_direct.md`.
- **Effort**: **cheap** (switch to the constant if convergence is
  preferred).

### C17. `materi_direct_mc` (validation-suite) target stale after C14 — RESOLVED 2026-10-03

- **Resolution**: input corrected to constrain `vely` at all four nodes
  (`bounda_unknown 0 -ra 1 2 3 4 -ra -vely`, the probable intent). The
  target `sigxy` 1 +- 0.3 holds again on the GNU (rc 0), as on the
  Professional with the same constraints. The validation-suite is
  gitignored, so the input change lives in the working tree only.
- **WU1b (F4 T6f K21, 2026-10-12)**: the principal tension cap is lifted
  too (`group_materi_plasti_tension_direct 0 1.e10`), target `sigxy`
  1 +- 1e-6 (GNU exactly 1 every step); same rewrite for `cd_method` and
  `cd_geom` (all `vely` nodes). Professional 02-08-2026: exactly 1 with
  `-updated_linear` (also the old input); with `-updated` it gives
  2.95 .. 18.69 at t = 1 and so does the GNU with `-updated` (18.6915
  vs Pro 18.6915; `cd_method` 18.0374 vs 18.0375). The "Pro 18.0 vs 1.0"
  of the WU1b investigation was a translation artifact
  (`-updated_without_rotation` has no Professional equivalent; on these
  shears it behaves as the Pro `-updated_linear`, both sigxy 1, not as
  `-updated`), NOT an MC-direct divergence.

- **Symptom**: since `d17461e` the plane MC cut-off without
  `tension_direct` caps the principal tension at 0 (Professional rule).
  `materi_direct_mc` constrains `vely` only at nodes 1 and 4
  (`-ra 1 4 -ra` is a list, not a range), so the accumulated compression
  plus the free nodes collapse the element at t = 0.7: `sigxy` 1 for
  t <= 0.6, then 0.129, 0.031, 0.043, 0.057 (target 1 +- 0.3, rc 1). The
  Professional with the same constraints collapses at the same step
  (sigxy 1 then ~0); with all four nodes constrained both binaries keep
  sigxy 1 (sxx = syy -100.87 GNU vs -100.90 Pro with `-updated_linear`),
  and with `-updated` the GNU history follows the Professional
  (1.916..12.06 vs old GNU 2.95..18.69).
- **Proposed fix**: corpus decision — constrain nodes 2 and 3 (the
  probable intent) or recalibrate the target; not done in C14 (the
  validation-suite was outside its edit surface).
- **Effort**: **cheap**.

### C18. Default memory with `materi_displacement`: the Professional behaves as `-total_linear` — RESOLVED 2026-10-07 (F3 T2)

- **Resolution**: `materi_memory_default()` returns `-TOTAL_LINEAR` with
  `materi_displacement` (manual 6.797), adopted together with C8; test
  `materi_memory_default_displacement1` (column disx 0.5 = Pro).
  `mohr_coul_direct7` regression tracked as C41, sfnet `temp5` in B13.

- **Symptom**: after R10 the GNU default is `-updated_linear` for every
  kinematics. With `materi_displacement` and no memory record the
  Professional responds as `-total_linear` (no coordinate update). The
  C14 column (2 quad4, top sheared by 1) still differs: node 3 `disx`
  GNU 0.472 vs Pro 0.5. The GNU updates the coordinates for every memory
  except `-TOTAL_LINEAR` (`elem.cc`, around line 569).
- **Rejected**: mapping the default to `-total_linear` when
  `materi_displacement` is initialized (variant A2) breaks Pro
  `mohr_coul_direct7` and sfnet `temp5`.
- **Proposed fix**: resolve together with the mesh default (C8).
- **Effort**: **large** (tied to C8).

### C19. Explicit `-updated_linear` on a `-follow_material` mesh: reference vs current gradient — RESOLVED 2026-10-07 (F3 T2)

- **Resolution**: the `NODE_START_REFINED` reference-gradient path
  (`c945833`) was removed; tests `materi_memory_updated_linear_current1/2`
  (bar 0.407136 = Pro; column 0.52048 vs Pro 0.52093, in-step geometry
  divergence, see DIVERGENCES-PROFESSIONAL.md).

- **Symptom**: uniaxial stretch to twice the length, explicit
  `group_materi_memory -updated_linear` and `mesh -follow_material`:
  the Professional builds the increment on the current geometry
  (sigxx 0.69565), the GNU on the reference geometry (`NODE_START_REFINED`,
  sigxx 1.0). The default memory already uses the current geometry
  (R10). Measured as a bar in
  `manual-developer/group_materi_memory_updated_linear.md` section 6.
- **Proposed fix**: drop the reference path once the mesh default (C8)
  matches the Professional `-fixed_in_space`.
- **Effort**: **medium**.

### C20. `-updated_jaumann` memory not implemented — RESOLVED 2026-10-08 (F3 T2)

- **Resolution**: `UPDATED_JAUMANN` implemented (linear incremental strain,
  stress rotated with R = I + 0.5(F-F^T), manual 2.2.1); simple shear
  identical to the Professional (tests
  `materi_memory_updated_jaumann_shear1/2`).

- **Symptom**: manual Professional 6.685 lists `-updated_jaumann`; the GNU
  does not accept it.
- **Proposed fix**: add the value with a Jaumann stress rate; verify
  against the Professional in simple shear.
- **Effort**: **medium**.

### C21. `control_materi_updated_apply -yes`: the Professional ignores its manual (deliberate divergence) — DECIDED 2026-10-04 (class A)

- **Symptom**: manual 6.152: `-yes` makes any non-specified memory
  `-updated`. The Professional 02-08-2026 binary ignores it (simple shear
  stays 0 / 0.5 / 0 for displacement, `-follow_material` and
  `-fixed_in_space` kinematics, index 0 and 1). The GNU follows the
  manual: 0.231098 / 0.420739 / -0.228598.
- **Decision**: project owner, 2026-10-04: follow the manual.
- **Evidence**: `validation-suite/test-2026/materi_memory_default_updated_apply1.dat`
  (the Professional fails its targets); no corpus input uses `-yes`.
- **Effort**: **cheap** (drop the `-yes` branch of
  `materi_memory_default()` if the binary behaviour is preferred).

### C22. `hypo12` (Pro `other`) marginal target miss after R10 — DEFERRED (class B, F4 T6f LOW queue, owner plan 2026-10-17) — CLOSED 2026-11-29 (class D)

- **Deferred (2026-10-17)**: a 1.02e-3 miss for a 1e-3 tolerance on a
  Professional file; revisit with the Masin kernel calibration (K14).

- **Symptom**: Masin model without a memory record; with the
  `-updated_linear` default `sigyy` misses its target by 1.02e-3 for a
  tolerance of 1e-3 (passed with the old `-updated` default). The file
  belongs to the Professional distribution; its target is not edited.
- **Proposed fix**: none required; revisit with the Masin kernel
  calibration.
- **Effort**: **cheap**.
- **Resolution (2026-11-29, owner "si")**: step sweep. GNU sigyy(t 0.1) -143.4945 / -143.4940 with dt 1e-4 / 1e-5 (converged); Professional -143.4948 / -143.4030 (misses its own target by 0.093 at dt 1e-5; early path t 1e-3 -80.394 / -81.430, GNU -80.192 / -80.191). The target is a time-discretisation value of the Professional: class D C22-HYPO12-DT. The early-path difference belongs to K14 (intergranular tangent hyhis3).
### C23. `dofid_no` — uninitialized values in the `dof.21` print — RESOLVED 2026-10-05

- **Resolution**: the root cause was NOT an uninitialized `get_new_dbl()`
  buffer but the dof loop of `print_dof()` (`print_hi.cc`): it iterated
  `ipuknwn` over all `nuknwn` value/derivative entries, printed each
  vector/stress block once per entry (shifted into the next dof) and read
  `node_dof[ipuknwn*nder+...]` past the end of the `NODE_DOF` record
  (the next nodes' values and, for the last nodes, heap memory past the
  database array). The loop now runs over the primary unknowns as
  `print_vt.cc` does. `dof.21` 768 lines (20 garbage) -> 48 lines, two
  runs byte-identical; every `dof.*` file is now one line per node per
  component (the documented layout). F0 T6, docs
  `manual-*/print_dof_component_loop.md`. The same loop pattern in the
  FRD/gmsh printers is C24; the uninitialized-buffer audit is C25.


- **Symptom**: `control_print_dof_id -no` (validation-suite `dofid_no`)
  writes 20 of 768 lines of `dof.21` with heap garbage (`6.9e-310`,
  different on every run) at node (1,1). Found by the F0 T4 old/new A/B
  (2026-10-05); present in both binaries, unrelated to the
  `generate.cc` `element_dof` fix. The run and its file check (3
  columns) pass.
- **Proposed fix**: find the uninitialized buffer in the `print_dof()`
  path for the `-no` id layout (same pattern as the generated
  `element_dof`: a `get_new_dbl()` without `array_set()`).
- **Severity**: **LOW**. **Effort**: **cheap**.

### C24. `print_frd` / `print_gmsh` — repeated blocks and out-of-record reads — RESOLVED 2026-10-05

- **Resolution** (F1 T1): `print_frd()` and `print_gmsh()` now loop over
  the primary unknowns like `print_vt.cc` / `print_dof()` (type, label
  and dof type at `iuknwn = ipuknwn*nder`, step `nval`). FRD 2D vector
  blocks write 0 as third component (it read the next dof); gmsh field
  names are built from the dof type (`node_materi_velocity_0`, Pro base
  names). Test `test-2026/print_frd_gmsh_dof_loop1` (quad4, `derivatives`):
  68 -> 5 FRD blocks, 324 -> 17 gmsh `node_` fields, values equal to the
  first block of each dof of the Professional 02-08-2026; checked in
  `build_safe.sh`. The existing `freq_timeint`/`freq_timestep` FRD checks
  only read the `100CL` time and are unaffected. Remaining layout
  differences: C27. Docs `manual-*/print_dof_component_loop.md`.


- **Symptom**: `print_fr.cc` (`print_frd`, result blocks, line ~229) and
  `print_gm.cc` (`print_gmsh`, node data, line ~442) use the same loop as
  the old `print_dof()` (C23): `for ( ipuknwn=0; ipuknwn<nuknwn_;
  ipuknwn++ )` with `dof_scal_vec_mat[ipuknwn]` and `base_indx =
  ipuknwn*nder_`. Each vector/stress result block is written once per
  stored value/derivative entry, and the indices run past the end of the
  `NODE_DOF` record (garbage for the last nodes, worse with
  `derivatives`).
- **Proposed fix**: the primary-unknown loop of `print_vt.cc` /
  `print_dof()` (`npuknwn = nuknwn/nder`, step `nval`, type from
  `dof_scal_vec_mat[iuknwn]`). Changes the number of FRD/gmsh blocks: the
  `freq_*` and gmsh checks of `build_safe.sh` need review.
- **Severity**: **LOW** (output files only). **Effort**: **cheap**.

### C25. Uninitialized-buffer audit follow-ups (F0 T6) — item 1 RESOLVED 2026-10-17 (`efff819`); rest RESOLVED 2026-12-12

- **Resolved (2026-12-12)**: items 2 and 3 and the `mpc.cc` / `nonloc.cc` side findings fixed (`print_te.cc`, `print_pl.cc` zero the `NODE_EIGEN` buffer before each read; `split.cc` zeroes `ddum` after the geometry loop; `mpc.cc` sizes the factor buffer to the record; `nonloc.cc` writes back only averaged elements). Suite unchanged (1857 OK). Details: `manual-developer/db_buffer_contract.md`.

- **Status (2026-10-17)**: item 1 fixed (`efff819`: `pef_vel_prev`
  zeroed after every reallocation). The `print_beam_force_moment.cc`
  work array (now `work[3]`) and the `interface.cc` `free()` are already
  gone. Deferred: item 2 (`print_te.cc`/`print_pl.cc` NODE_EIGEN reuse,
  probably unreachable), item 3 (`split.cc` geometry output in the zero
  fallback) and the `mpc.cc` / `nonloc.cc` side findings: outside the
  LOW-queue edit surface, none observed in the corpora.

- **Audit**: every `get_new_dbl(` / `new double[` site in `*.cc` was
  checked for the `a32ea74` pattern (buffer partly assigned, then PUT or
  printed): none confirmed. Uncertain or related items, not fixed:
  1. `calcul_force.cc` ~2824: `pef_vel_prev` is reallocated larger
     without zeroing (only the first allocation is zeroed); a node
     inactive at refresh and active later would read garbage `vprev`
     into the `post_element_force` inertia share. Fix:
     `array_set( pef_vel_prev, 0., need )` after the reallocation.
  2. `print_te.cc` ~151 and `print_pl.cc` ~436: `NODE_EIGEN` read with
     `GET_IF_EXISTS` into a reused buffer; a node without the record
     prints the previous node's values (so.cc writes it for every active
     node, so probably unreachable).
  3. `split.cc` ~55-68: the zeroed `ddum` is also the output array of
     `geometry()`, so the "zero" fallback passed to `create_node` may hold
     geometry results (contamination, not uninitialized memory).
  4. Side findings: `print_beam_force_moment.cc` ~282 passes a
     one-element `ddum` as the 3-element work array of `array_distance`
     (stack overflow); `interface.cc` ~1044 `free()`s `new[]` memory;
     `mpc.cc` ~1050 reads `MPC_NODE_FACTOR` into an `nmaster` buffer
     before clamping its length; `nonloc.cc` ~326 PUTs a stale
     `ielem_dof` when `ielem_nonloc==0`.
- **Severity**: **LOW** (edge cases, none observed in the corpora).
  **Effort**: **cheap** each.

### C26. `control_print_dof -separate_index` file layout differs from the Professional — RESOLVED 2026-11-25

- **Resolution** (owner 2026-11-25: follow the Professional): `print_hi.cc`
  `print_dof()` writes one file per dof `<dof>.<suffix>` and one per
  direction `coord_<idim>.<suffix>`, `%.12e`, rewritten per print; byte-equal
  to the Professional 02-08-2026 (`test-2026/control_print_dof_files1`).
  The `control_print_dof_id` default stays the manual's `-yes` (class D row
  DOF-ID-DEFAULT; the Professional writes no node column without the record).

- **Symptom**: `dofid_no` (converted to the Pro dialect) with
  `control_print_dof 21 -separate_index`: the Professional 02-08-2026
  writes one file per dof (`disx.21`, `disy.21`, `sigxx.21`, ...,
  `coord_0.21`, `coord_1.21`), each line `x y value` in `%e` with 12
  digits; the GNU writes one `dof.21` with the components one after
  another (`x y value`, short `%g`). The values per component agree
  (e.g. `disy` 0.002 at the top nodes) after `f22ba98` (C23); before it
  the GNU file also repeated blocks and read past the record.
- **Proposed fix**: follow the Professional layout (one file per dof name,
  Pro number format) or document the GNU layout as a divergence;
  check `control_print_dof_id` interplay and the build_safe `dof.*`
  checks.
- **Severity**: **LOW**. **Effort**: **cheap/medium**.

### C27. FRD / gmsh file layout differs from the Professional — RESOLVED 2026-11-25 (= Professional, class B triage)

- **Symptom** (found by F1 T1, `print_frd_gmsh_dof_loop1` converted and
  run on the Professional 02-08-2026): the dof values agree, the layout
  does not. FRD: the Professional writes a `1PSTEP` + `100CL` header per
  result block, vector blocks with 4 components (`V1 V2 V3 ALL`, all
  with `icind1 = 1`), the names `VELOCITY` (GNU `VELO`), `S11..S13`
  (GNU `SXX..SZX`), `T11..T13` (GNU `EXX..EZX`), extra non-dof blocks
  (`BOUNDA_X/Y/D`, `BOUNDARY`, `REACTION`), its own header lines
  (`1UDATE`, `1UTIME`, `1UPGM CalculiX`), and with `derivatives` one
  block per value AND derivative entry, whose values are shifted into
  other dofs (the C24 defect class, in the Professional). gmsh: the
  Professional writes vectors/tensors as ONE 3/9-component field
  (`node_materi_velocity`, `node_materi_stress`), element fields from
  the integration points (`element_materi_stress`), plus
  `node_bounda_dof_*`, `node_boundary`, `*_rhside`, `element_group`,
  `element_flux_temperature`; the GNU writes one scalar field per
  component (`node_materi_velocity_0`) and nodal averages per element.
- **Proposed fix**: decide per format which Professional conventions to
  follow (post-processors: CalculiX cgx, PrePoMax, FreeCAD, gmsh); do NOT
  copy the derivative-block defect.
- **Severity**: **LOW** (output files only). **Effort**: **medium**.
- **Resolution** (2026-11-25, owner: "sigamos al Pro salvo en derivatives y
  documentemos esa pequeña divergencia"; odd/tasks/user-manual.md T8/T9):
  both layouts measured on the Professional 02-08-2026 and reproduced.
  FRD (`print_fr.cc`): Pro header, Tochnog numbers, linear corner
  elements, `1PSTEP`/`100CL` per block, scalar/vector/matrix order, Pro
  names with `ALL`, `BOUNDA_*`, `BOUNDARY`, `FORCE_GR`, `REACTION`, ` 9999`
  at the end of the run, `<base>_%03ld` / `_%04ld` files. gmsh
  (`print_gm.cc`): `$Comments`, Tochnog ids, dummy points, `$PhysicalNames`,
  bounda/boundary record blocks, one multi-component `node_<dof>` block per
  dof, `node_<dof>_rhside`, integration-point means `element_<dof>`, new
  record `element_flux_temperature` (`elem.cc`), `<base>_%03ld` / `_%04ld`
  files, step tag = prints into the file. Not copied (DIVERGENCES class D
  C27-FRD, C27-GMSH): the derivative blocks / shifted rhside, the FRD matrix
  column swap, 3C count and 4-node tria6, negative zero, the gmsh quad8 map,
  the 2D beam-rotation z flag and the ElementNodeData layout. Tests
  `test-2026/control_print_frd_layout1-7`, `_frd_matrix1`,
  `control_print_gmsh_layout1/2`, `_files1`, `_derivatives1` (md5 = the
  Professional output). Residuals (not separate items): `BOUNDARY` /
  `node_boundary` of tet10, prism6/prism18 and bar3 meshes
  (`element_normal_sides` does not cover them); gmsh `node_bounda_force`
  not written (no per-node GNU record); 2D beam rotation (GNU `rotz` only).

### C28. `node_force` applied with the opposite sign (and doubled in a 1D probe) — RESOLVED 2026-10-06 (F1 T6)

- **Symptom** (found by F1 T3, K04 `force18` probes on the Professional
  02-08-2026): Pro `force18` with `node_force 2 1.0` instead of the
  `force_point`: Pro node 2 `velx` +1, GNU −2. `dof.cc`
  `parallel_new_dof_before()` does `node_rhside -= node_force` (the
  `force_point` had the same sign error, fixed in F1 T3), and the
  magnitude is doubled in this 1D bar2 model (cause not traced).
  `delete.cc` (mesh_cut node forces) negates the stored value to
  compensate the sign (documented there).
- **Proposed fix**: add the force (`+=`), drop the `delete.cc`
  negation, trace the factor 2, A/B the corpus inputs with `node_force`.
- **Resolution** (F1 T6): `dof.cc` adds the force; `delete.cc` stores the
  mesh_cut substitute without the negation (mesh_cut_1 `node_force 6` +1
  = Pro). The factor 2 is not a double application: the reversed load
  compressed the unit bar by exactly its length (singular zero-length
  element; `node_force 2 -1.0` still gives GNU -2 / Pro -1, `-0.5` both
  -0.5). Probes 1D/2D/3D = Pro. Corpus A/B: only `node_force_inertia`
  changes (stale target, B12, retargeted to -20.11).
- **Severity**: **MEDIUM** (wrong load direction). **Effort**: **cheap/medium**.

### C29. `group_condif_conductivity` with one value per direction not accepted — CLOSED 2026-11-26 (diagonal anisotropy, Professional class D)

- **Decision** (owner 2026-11-26: follow the manual and document that the
  Professional is not followed because it does not do it correctly; the
  adopted model is not perfect but moves towards real anisotropy): the GNU
  accepts 1..ndim values and applies them as a diagonal conductivity in the
  global axes (`condif.cc` `condif_conductivity_get()`, `general.cc`,
  `elem.cc` flux). Measured Professional 02-08-2026: it parses 1..ndim
  values but uses only the first one (DIVERGENCES C29, class D). Tests
  `condif_conductivity_anisotropic1/2`. Remaining improvement: a full
  tensor (off-diagonal terms or rotated principal axes).

- **Symptom** (F1 T3, Pro test `condif11`): `group_condif_conductivity 0
  0.1 0.1` is a PARSE error in the GNU ("I do not know : 0.1"); the
  Professional accepts it (anisotropic conductivity, as
  `group_groundflow_permeability`).
- **Proposed fix**: accept ndim values, isotropic when one value.
- **Severity**: **LOW**. **Effort**: **cheap/medium**.

### C30. `mohr_coul_direct4` (Pro `other`): the Professional does not enforce the interface Mohr-Coulomb strength (deliberate divergence) — DECIDED 2026-10-06 (class A)

- **Symptom** (F1 T3, audit K04): interface shear test (phi 0.2 rad,
  c 1, normal stress -1, top displaced 1 at t = 1 and held to t = 100).
  Manual Professional 6.632: maximum friction c + |Fn| tan(phi) = 1.2027.
  The GNU returns to it at once (sigxy 1.2027 from t = 1, `disx(3)`
  0.3007, status plastic). The Professional 02-08-2026 stays at the
  elastic 2.0 with status `-plastic` (t = 1: 1.99994, t = 5: 1.9911,
  t = 20: 1.8283, t = 50: 1.0953) and ends below the strength at
  t = 100 (0.40976, status `-elastic`, target `disx` 0.10244).
- **Root cause**: Professional behaviour (no immediate return, slow
  drift), PRO-suspect; the GNU follows the manual.
- **Decision** (project owner, 2026-10-06): deliberate divergence. The GNU
  keeps the manual 6.632 immediate return to the strength; the
  Professional's slow drift looks like an artefact of its own integration
  and is not imitated. Recorded in "Differences with the Professional
  version" of `manual-user/` and `manual-developer/group_materi_plasti_mohr_coul_direct.md`.
- **Severity**: **LOW** — deliberate divergence; the GNU follows the manual.
  **Effort**: —.

### C31. `tet10` integration rule is only degree 1 (Pro `tet10_2` under gravity) — RESOLVED 2026-10-09 (F4 T4)

- **Resolution (F4 T4, option (c), project owner 2026-10-09)**: the
  Professional's Keast 5-point rule (`polynom.cc`), its linear
  least-squares nodal recovery `1,L1,L2,L3` (`miscel.cc`) and a positive
  HRZ lumping of the principal-dof inertia/capacity (`general.cc`,
  corner V/36, mid-edge 4V/27; deliberate divergence TET10-HRZ: the
  Professional row sum gives the corner -V/20 and its dynamics fail).
  `tet10_2` sigzz -1.00000000515 (Pro -1); tests
  `test-2026/tet10_body_load1`, `tet10_mass_hrz1`,
  `tet10_dynamic_gravity1`. Found on the way: the Professional
  `post_point_dof` inside a tet10 interpolates linearly from the corners
  (DIVERGENCES TET10-PPOINT, pending decision).


- **Symptom** (F1 T3, audit K04): `tet10_2` (hex8 -> h -> p -> split into
  48 tet10, gravity): GNU post-point sigzz -0.894 (nodal sigzz at z = 0
  between -0.94 and -0.88, top disz -0.48..-0.56), Professional exact -1
  / -0.5. A single hex27 (no split) is exact in the GNU; `tet10_1`
  (prescribed strain, no body force) passes.
- **Root cause**: `polynom.cc` TET10 branch: nodal quadrature with weight
  ~0 (EPS_TRIANGLE) at the corners and 1/6 at the 6 mid-edge nodes. On a
  tetrahedron this rule is exact only for linear integrands (the
  triangle analog, mid-edge 1/3, is degree 2): the quadratic stiffness
  and the consistent body load (corner share -V/20, mid-edge V/5) are
  wrong.
- **Experiment** (scratch build, not committed): the degree-2 nodal rule
  (corners -1/20, mid-edge 1/5) makes `tet10_2` exact (-1.0000000058),
  `tet10_1` stays exact.
- **Options**: (a) that nodal rule: exact, but NEGATIVE corner weights,
  so the lumped inertia/capacity (general.cc, h = delta at nodal points)
  becomes negative at the corners; (b) a 4/5-point Gauss rule: breaks
  the npoint == nnol assumption of the element_dof storage; (c) (a) for
  the stiffness/loads plus a separate positive lumping (HRZ) for the
  inertia. Needs a design decision and an A/B on the sfnet tet10 inputs
  (`tet10`, `refine4`, `ho_othr1/2`, `examp*`).
- **Decision** (project owner, 2026-10-06): moved to **F4** (design +
  corpus A/B); not part of F1.
- **Severity**: **MEDIUM** (wrong quadratic-tet results under body
  loads/bending). **Effort**: **medium**.

### C32. K04 targets that are not GNU defects (`axisym9`, `distri2`) — CLOSED 2026-10-09 (F4 T4)

- **Closure (F4 T4)**: neither target is a GNU defect and nothing is left
  to do here.
  - `axisym9`: the row was stale. The GNU already gave post_point sigxx
    0.00159154943 = Professional (0.001591549431; target 0.0015915 +/-
    1e-6) before F4 T4; the 0.00158902 of F1 T3 predates the Gauss
    alignment of the recovery. The forced 1-point axisymmetric rule
    (audit K20) it was attributed to was removed in F4 T4 and the value
    stays 0.00159154943.
  - `distri2` (post_point temp 0.998933 vs 0.999774 +/- 1e-4):
    `control_distribute -normal` random field; both binaries draw a valid
    N(1, 2e-3) (GNU mean 0.99995 / std 0.00203, Pro 0.99997 / 0.00201)
    from different random generators. The target encodes the
    Professional random sequence; no fix (DIVERGENCES DISTRI, class C).

### C33. `_visco` direct cut-offs: one-step-lagged relaxation time step and no visco on the principal tension cap — RESOLVED 2026-10-09 (F4 T3)

- **Resolution**: `set_stress()` reads `DTIME` at `VERSION_NEW`; the
  principal tension cap applies the tension `_visco` factor; in the full
  principal mode each law relaxes with its own `_visco` record. 12 direct
  probes and 2 incremental viscoplastic probes equal to the Professional
  02-08-2026; tests `materi_direct_visco_first_step1/2`,
  `materi_direct_visco_separate1`, `materi_plasti_visco_power_dt1`.

- **Symptom** (F1 T4, K13 probes on the Professional 02-08-2026, single
  quad4, E 1, nu 0.25, tension_direct 1e-3, `_visco` tm 2, eps_xx 2e-3 in
  one step dt 1): Professional sigxx 1.84914e-3 (= 2.4e-3 - (1 -
  exp(-0.5)) 1.4e-3), GNU 1e-3 (full cut). `compression_direct_visco`
  (same data, compression): Professional -1.84914e-3, GNU -2.4e-3 (no
  cut at all); `mohr_coul_direct_visco` full and plane mode: GNU no cut
  in the first step (sigxy 2.4e-3, Professional 1.7575e-3 / 1.7996e-3).
- **Root cause**: `stress.cc` `set_stress()` reads `DTIME` from
  `VERSION_NORMAL` (the previous step; 0 in the first step, so the
  factor 1 - exp(-dt/tm) is 0), every other module reads `VERSION_NEW`;
  and the principal tension cap (`direct_cap_principal_values`, full mode
  and plane mode without a tension normal) ignores the `_visco` factor.
  `visc_pl4` (1D, 200 steps) still ends at the target 1 in both.
- **Proposed fix**: `VERSION_NEW` in `set_stress()` (also used by the
  incremental viscoplastic laws: `lambda*dtime`, needs its own corpus
  A/B) and the visco factor on the principal cap.
- **Decision** (project owner, 2026-10-06): scheduled for **F4** (the
  `VERSION_NEW` change also touches the incremental viscoplastic laws and
  needs a corpus A/B); not part of F1.
- **Severity**: **MEDIUM** (`_visco` direct laws relax with the wrong
  time step). **Effort**: **cheap/medium**.

### C34. Direct cut-off shear plastic strain: the Professional writes twice the tensor value (deliberate divergence) — DECIDED 2026-10-06 (class A)

- **Symptom** (F1 T4, K13): since K13 the GNU stores the direct cut as
  plastic strain C^-1 (sigma_trial - sigma). Normal components and the
  yield value equal the Professional; the shear components differ by a
  factor 2: full MC cut `direct_plastic_strain_mc1` GNU eppxy
  2.04114892e-3 = dsig_xy / 2G (tensor), Professional 4.08229785e-3 =
  dsig_xy / G. The Professional's own total strain (eptxy) and its
  incremental-law plastic strain (von Mises shear probe: eppxy
  2.27831e-3 in both) are tensor components, and its epexy = eptxy -
  eppxy then violates sigma_xy = 2G epe_xy.
- **Decision** (project owner, 2026-10-06): **deliberate divergence**.
  The Professional writes the shear plastic strain of a direct cut as
  dsig / G (twice the tensor component) while its total strain uses
  tensor components; the GNU keeps the tensor value so that
  sigma = C (eps - eps_p) holds. Documented in "Differences with the
  Professional version" of `direct_plastic_strain.md` (user and
  developer manuals) and in the SEGUIMIENTO "Descarte de features"
  table.
- **Severity**: **LOW** (output only). **Effort**: —.

### C35. One-equilibrium-iteration lag of the whole material state (audit K02) — RESOLVED 2026-10-10 (F4 T5), gated families resolved 2026-10-11 (C52, C53)

- **Symptom** (F1 T5, Professional 02-08-2026, sfnet `spring4` converted:
  rigid translation velx 1, `materi_strain_total`, one equilibrium
  iteration): GNU node and integration-point eptxx = sigxx = -0.01,
  element_dof velx 0.5; Professional 0 / 0 / velx 1. With 3 iterations
  both give 0.
- **Root cause**: the constitutive evaluation (and the stored
  integration-point state ELEMENT_DOF) of an iteration uses the
  PRE-solve velocity; the hoisted post-solve pass of `top.cc` only
  re-assembles the nodal STRESS and only with `stress_recovery_absolute`
  (off with `materi_strain_total`), so the strain/stress state of the
  last iteration lags the solved velocity. The Professional evaluates the
  material on the post-solve velocity (ip velx 1).
- **Why parked**: a fix is a post-solve material pass that also updates
  the integration-point history (ELEMENT_DOF) and the incremental
  non-principal dofs (general() denominator/inertia), i.e. a change of
  the iteration scheme for every model with few iterations; needs a
  design decision and a full corpus A/B (the audit counted 6 tests that
  vanish at 5 iterations and 10 that improve).
- **Decision** (project owner, 2026-10-06): scheduled for **F4** (design +
  full corpus A/B); not part of F1.
- **Severity**: **MEDIUM** (one-iteration models report a lagged state).
  **Effort**: **medium/large**.
- **Resolution** (F4 T5, project owner 2026-10-10): post-solve material
  state pass as the default (`top.cc`, after the equilibrium loop:
  `iteration_start(); element_loop(); parallel_new_dof_diagonal;
  mpc_node_apply()`; `material_state_post_pass` makes `elem.cc` skip the
  matrix store). It replaces the stress-only sync except for the gated
  families: inertia, slide, contact (temporary divergence, DIVERGENCES
  class B `POSTPASS-GATE`). Verified: probes = Professional (`spring4`
  eptxx 0, plastic bars eppxx 0.01, stretch velx 0.5 every step); matrix
  vs no-matrix byte-identical; corpus A/B: see SEGUIMIENTO F4 T5 row.
  Exposed and fixed first: C51 (hardsoil kappa read). Docs:
  `manual-*/post_solve_material_state_pass.md`.
- **Widening criterion**: a gated family is enabled only after the pass
  is extended to its physics (`slide()` / `parallel_contact` called
  consistently, consistent inertia update) and the probes + full corpus
  A/B on omen show no test moving away from the Professional.

### C36. `group_materi_elasti_young_power` next to `group_materi_elasti_young`: the Professional adds both stiffnesses — DECIDED 2026-10-06: deliberate divergence, option (a) (audit K06)

- **Symptom** (F2 T1, Professional 02-08-2026, validation-suite `myoung6*`
  converted): `myoung6_e2` (law clamped to E2 = 3000, `young` 1000) Pro
  sigyy -5.3846 (stiffness 4000), GNU -4.0385 (3000); `myoung6_e3` (law
  clamped to 800) Pro 1800, GNU 800; `myoung6` Pro -3.3485, GNU -1.6657.
- **Measured**: without the `group_materi_elasti_young` record the Pro
  equals the GNU on all three (-4.0385, -1.0769, -1.6742 vs -1.6657).
  With `materi_history_variable 1` the Pro reports the "calculated young"
  (manual 6.661) as 3000 on `myoung6_e2` while its stress needs 4000: the
  Professional builds C(young) + C(E_law), the same accumulation the GNU
  2014 code had (removed in Sprint 10).
- **Manual**: theory 2.2.2 "the young's stiffness modulus is made a
  function of the average stress state: E = E0 + E1 (p/p1)^alpha" and the
  history variable of 6.661 both say the law IS the modulus; the manual
  is silent on combining it with a separate `group_materi_elasti_young`.
- **Options**: (a) keep the GNU (law = modulus, manual reading; the
  `myoung6*` targets stay; documented divergence from the binary);
  (b) follow the binary (add C(young) when both records exist; retarget
  `myoung6`, `myoung6_e2`, `myoung6_e3`; `myoung6_apply` with
  `materi_elasti_young_power_apply -no` must then be re-measured on Pro).
  Only the validation-suite `myoung6*` family and Pro `validation_14_mesh`
  use the record. `group_materi_elasti_poisson_power` is NOT affected:
  there the Pro replaces the poisson ratio (fixed in F2 T1).
- **Decision (project owner, 2026-10-06)**: option (a), deliberate
  divergence. The GNU follows the manual (theory 2.2.2, 6.661: the power
  law IS the modulus); the code and the `myoung6*` targets stay. Recorded
  in SEGUIMIENTO "Descarte de features" and in "Differences with the
  Professional version" of `manual-user/` and
  `manual-developer/group_materi_elasti_young_power.md`. No code change.
- **Severity**: **LOW** (input with both records only). **Effort**:
  **cheap** either way.

### C38. `control_support_edge_normal_stiffness_freeze` is parse-only — RESOLVED 2026-11-26 (Professional semantics, class B triage round 3)

- **Manual** 6.381: with `-yes` the stiffness FORCES of
  `support_edge_normal` are frozen at their present value (gravity with
  support stiffness first, then vibration with damping only).
- **GNU**: parsed and accepted, no effect (the earlier note "meaningful
  only with plasticity" misread the manual).
- **Measured** (F2 T2, Pro `support_edge_normal_3`): Professional disy
  5.00999e-4 with the record, 5.00998e-4 without; GNU 5.00998e-4 (after the
  damping-tangent fix). The target (tolerance 1e-6) passes either way.
- **Proposed fix**: at the control index with the record, store the
  per-node stiffness force `k u` (normal and tangential) and use it
  instead of `k u` (and drop `k*dt` from the matrix) while frozen.
- **Severity**: **LOW**. **Effort**: **cheap/medium**.
- **Resolution (2026-11-26)**: 26 Professional probes showed that a `-yes`
  at index i does not act during i: it freezes `k u` at the END of i for
  the following indices (a later `-yes` captures again; index 0 captures
  before the first step), which is why the effect on
  `support_edge_normal_3` was only 1e-9. Implemented in `area.cc`
  (displacement image captured by `support_edge_normal_freeze_update()`,
  no k*dt in the matrix while frozen): 23 probes identical to 9 digits.
  The Professional ignores `-no`; the GNU releases the forces at the end
  of the `-no` index (class D SUPPORT-FREEZE-NO, owner decision). Tests
  `support_edge_normal_freeze0/1/2/3`, `_freeze_release1`.

### C37. 3D beam: the GNU beam is planar, the Professional beam is a full 3D frame element (audit K17 `trubea2/3`) — RESOLVED 2026-11-02

- **Symptom** (F2 T2, Pro `other/trubea2`, `trubea3`): a truss-beam along x
  loaded in z (x-z plane) or in the y-z plane: GNU bicg breakdown, disz
  2e5; Professional 02-08-2026 disz 0.00333 and roty/rotx reactions
  exact. `trubea1` (x-y plane) and `trubea4` agree.
- **Root cause**: `beam_3d()` (`beam.cc`) maps a 2D beam into ONE plane
  given by the GNU-only `group_beam_plane` (default -x -y); out-of-plane
  bending has no stiffness. The Professional (manual 6.590-6.592) has a
  3D beam with local axes: `group_beam_inertia Iyy Izz J` (two bending
  planes + torsion), `group_beam_direction_z` (default: an arbitrary
  normal in 3D), output `element_beam_direction`.
- **Why parked**: a new 12-dof 3D frame element (local triad, torsion,
  both bending planes, -updated large rotations, beam force/moment output
  in local axes, `print_beam_force_moment`), not an isolated fix.
- **Severity**: **MEDIUM** (any 3D beam out of the x-y plane). **Effort**:
  **large**.
- **Status**: **RESOLVED 2026-11-02 (F5 T2 V4d)**: the 12-dof local-axes
  beam `beam_local()` of F5 T2 V4c is now used for every 3D beam, with the
  Professional default local z (owner decision "Me gustaría tener vigas 3D
  nativas"); the planar 3D path was removed. `trubea2` / `trubea3` = the
  Professional (node_dof and node_rhside, disz 0.0333, roty -0.005 /
  rotx 0.005); the sfnet `trubea2` target (`node_rhside 1 -roty` +1e-2)
  carries the old planar sign, the Professional gives -1e-2 too.
  Test `beam_3d_default_axes1` (14 directions = Professional probe `obl`).

### C39. K17 residuals: inactive-element nodes, `update2`, `truss13` (audit K17) — `update2` RESOLVED 2026-11-28 (= Professional, owner decision 2026-11-28) — CLOSED 2026-12-08 (bookkeeping: nothing open)

- **`truss8`** (Pro `other`): a truss born at t = 1 (`group_time`), node 1
  driven by a constant velocity 0.1 from t = 0. Node 2 disx 0.1 in both
  (target); node 1 disx GNU 0.2, Professional 0.1: the Professional does
  not move a node that has no active element (manual 6.769 is silent).
  **RESOLVED 2026-10-06** (project decision: follow the Professional;
  F2 T2c, hash in `odd/tasks/f2-medium-bugs.md`): `bounda.cc`
  `bounda_node_dormant()` skips `bounda_dof`/`bounda_unknown` on a node
  whose elements are all inactive by `group_time`; truss8 node 1 disx
  0.1 = Pro at every step; test `group_time_bounda_dormant1`. The death
  residual is **RESOLVED 2026-11-26** (C39-DEATH, class B triage round
  3): with the default `global_node_dof_empty -yes` the free nodes of a
  dead group were already at rest as in the Professional; with `-no` the
  Professional still drives the nodes of inactive elements (death, birth,
  `-method1`) by `bounda_dof` and now so does the GNU. Tests
  `group_time_empty_no_bounda1/2`, `mesh_activate_gravity_method1_empty_no1`.
  `mesh_delete` not measured.
- **`dynamic3`** (Pro `other`): implicit truss dynamics without
  `materi_dynamic`; the target node passes, node 2 disx GNU 32.66 vs Pro
  60.44. Same gap as C11 ("plain implicit truss case"); tracked there.
- **`update2`** (Pro `other`): NOT a truss case (misclassified in K17): a
  -updated quad cantilever 100 x 10, E = 1e7, edge force 1e6 with
  `force_edge_normal_factor`, p-refinement. GNU "solution seems to
  diverge" (veliy -86434), Professional veliy 12.243 (target 12.24).
  **RESOLVED 2026-11-28** (class B triage round 3, owner "me parece
  bien"): not a material robustness problem. The trigger is `mesh
  -follow_material` (with a fixed mesh GNU = Professional to 12 digits;
  p-refinement and `-updated` vs `-updated_linear` do not matter). The
  right edge carries `force_edge_normal 1e6` with the spatial factor
  0.5 - 0.1 y, a pure end moment over the section; the GNU evaluated the
  factor at the moved coordinates, so the moment turned into a net axial
  force -1e6 * u (u = tip deflection) and the run diverged. The
  Professional evaluates `force_edge_factor` and
  `force_edge_normal_factor` at the reference coordinates (rigid
  translation probes = Professional to 10 digits when the GNU mesh is
  moved once per step as in the Professional, 8e-6 with the GNU timing);
  `area.cc`
  `edge_factor_coord()` now does the same. `update2` gives veliy 12.2838
  (target met). Measured at the same time: `force_volume_factor` is at
  the current coordinates in both programs (unchanged);
  `force_edge_water` takes the depth at the reference coordinates in the
  Professional and at the current ones in the GNU (class D
  WATER-EDGE-REFERENCE); `force_edge` keeps its fixed direction (dead
  load) and `force_edge_normal` follows the edge (follower) in both. The
  GNU moves the mesh in every equilibrium iteration, the Professional
  once per step (class A F3-INSTEP; dt sweeps show the GNU error 1x to
  4x smaller, same limit). Residual with `-quad9` sides: C154. Tests
  `force_edge_normal_factor_reference1`, `force_edge_factor_reference1`,
  `follow_material_end_moment1`, `force_edge_water_current_depth1`.
- **`truss13`** (Pro `other`): `control_mesh_truss_distribute_mpc` is not
  implemented (SEGUIMIENTO "PENDIENTE"); the truss across an interface
  carries no force in the GNU (Pro 5.0). Since C77 (2026-10-15) the
  resulting singular system is no longer accepted on the old absolute
  floor: the run stops with an explicit breakdown error after SuperLU
  and the band LU both refuse the matrix (rc 1 before and after).
- **Zero-force straight truss**: the first iteration of a straight truss
  under a transverse load is still singular (no force, so no geometric
  stiffness); the GNU prints "iterative solver broke down" and continues
  (C12), then converges (Pro `truss2/3/14` equal after F2 T2).
- **Status (2026-12-08, bookkeeping)**: the `truss13` bullet above is stale: `control_mesh_truss_distribute_mpc` is implemented and C128 (2026-11-27, `fa9d9d0`) made `truss13` give 5 / 5 with the default iterations, as the Professional (`manual-developer/control_mesh_truss_distribute_mpc.md`). The zero-force straight truss only prints the breakdown warning of its first iteration; the converged results equal the Professional. Nothing of C39 stays open.
- **Severity**: **LOW**. **Effort**: **cheap** (truss8 decision) to
  **large** (update2).

### C40. Element-target contact residuals (audit K05, after F2 T3b) — RESOLVED 2026-11-26 (Professional semantics, class B triage round 3)

- **Resolution (2026-11-26)**: (1) `contact.cc` `parallel_contact` stops
  with the Professional error "Error, a target element has all nodes on
  the boundary of the mesh." when the contacter is inside a target
  element whose nodes are all in `node_boundary` (measured: only then;
  a single layer that no contacter enters runs). (2) hex8 sides: the side
  test compares with `nnol_side`, the face lists are cyclic for the
  tensor node order, `project_point_exactly_on_quad` returns `weight[i]`
  for `coord<i>` (2 and 3 were swapped) and the weight buffer holds MNOL
  values. Top, bottom and y faces = Professional 02-08-2026 to 1e-7; the
  Professional finds no contact on the x faces (class D
  HEX8-TARGET-X-FACE). Measured on the way: without a target record the
  Professional stops, the GNU 2014 contact inputs rely on it (class C
  CONTACT-TARGET-REQUIRED, GNU extension, owner 2026-12-06). Tests
  `contact_element_target_single_layer1`, `_single_layer_free1`,
  `_hex8_1`, `_hex8_xface1`.

- **Fixed in F2 T3b (2026-10-07)**: with `contact_target_element_group`
  (manual 6.105) the target sides need `node_boundary` (6.875); the GNU
  never generated it (only `control_mesh_macro`, `adjust`, `delete` and
  hand-written input did), so the Professional inputs `contac1`, `contac4`
  and `axisym3` had no contact. `area.cc` `contact_node_boundary_set()`
  now generates it (nodes of unshared sides) when the group record is
  given and no node_boundary exists; contac1/contac4 = Pro exactly,
  axisym3 velx -9.99981e-4 (= Pro), 2D quad4 probe = Pro.
- **Open**: (1) the Professional refuses a target element whose nodes are
  all on the mesh boundary ("Error, a target element has all nodes on the
  boundary of the mesh", manual 6.105 "more than 1 layer"); the GNU runs
  it and gives a non-physical result (single-column probe: the far nodes
  move). (2) `parallel_contact` accepts a target side when
  `number_of_side_boundary_nodes==ndim`: a hex8 side has 4 nodes, so hex8
  targets are never detected (code reading, not measured on the Pro).
- **(3) Resolved 2026-11-02 (F5 T2 V3)**: `mesh_boundary -yes` (6.816) now
  fills `node_boundary` and `element_boundary` (`area.cc`
  `mesh_boundary_set()`, renamed from `contact_node_boundary_set()`). The
  Professional fills them in every run and marks every element: the GNU
  keeps the manual (default -no, only elements with a free side), owner
  decision 2026-11-02, DIVERGENCES MESH-BOUNDARY-DEFAULT (class A) and
  ELEMENT-BOUNDARY-ALL (class D).
- **Severity**: **LOW**. **Effort**: **cheap** (1, 2).
---

### C41. `mohr_coul_direct7` (Pro `other`): `-total_linear` with a velocity `mpc_node_number` tie (F3, 2026-10-07) — tie RESOLVED 2026-10-09 (F4 T2); residual RESOLVED 2026-11-28 (= Professional, owner decision 2026-11-28)

- **Residual resolved (2026-11-28, class B triage round 3)**: with any explicit `control_timestep_iterations` GNU and Professional 02-08-2026 give the same values bit for bit (1: sigzz -1.02424; 2: -0.944769; 3: -0.907855; >= 5: -0.900167). Without the record the Professional uses 3 equilibrium iterations when an mpc is active (`mpc_node_number` with or without factors, `mpc_element_group`, `mpc_geometry`; `mpc_apply -no` gives 2) and 2 otherwise; the GNU used 2. Fix (owner: "si"): `top.cc` `mpc_records_active()` makes the default 3 with an active mpc. Found on the way and fixed too: the full direct Mohr-Coulomb cut raises the middle principal to the new minimum when it ends below it (lower corner, Professional; visible with poisson 0). Tests `mpc_default_iterations1` (RED -> GREEN), `mpc_default_iterations2` (explicit 2 unchanged), `mohr_coul_direct_lower_corner1` (RED -> GREEN); `group_materi_plasti_mpc1`-`4` and `group_materi_plasti_bounda_druck_prag1` retargeted to the Professional values (they encoded the 2-iteration GNU). New item C153 (mpc slave that is also prescribed).

- **Resolution (F4 T2)**: root cause `mpc.cc` `mpc_node_apply()`: the
  post-solve re-sync set the slave VELOCITY but not its integrated
  displacement (`parallel_new_dof_diagonal` integrates `dis = dis_old +
  vel*dt` before the re-sync), so the slave displacement lagged one solve;
  with `-total_linear` the tied nodes 3/4 ended with disy -0.001808 /
  -0.001692. The slave displacement is now integrated with the slave
  velocity. Target met: sigxy 0.0998334 at every node (= Professional);
  tied nodes equal. Test `test-2026/mohr_coul_direct_mpc_total1`.
- **Residual (open, LOW)**: disy -0.00175 vs Professional -0.0018458 and
  sigzz -1.0084 vs -0.90785 (sigxx, sigyy, sigxy equal). Not the tie (both
  programs keep the tied nodes equal); belongs to the `mohr_coul_direct`
  cut under `-total_linear`, possibly through the stored direct plastic
  strain (C34), not verified. DIVERGENCES C41.

- **Corpus**: Pro `other` `mohr_coul_direct7` (exit-code pass before F3,
  fail after). The input has `materi_displacement` and no memory record,
  so since F3 (C18) the default memory is `-total_linear`, as in the
  Professional. With `-total_linear` and the velocity `mpc_node_number`
  tie of the input the GNU misses the target: node 1 sigxy GNU 0.102732
  vs target 0.0998334 (Professional meets it; GNU before F3, default
  `-updated_linear` with coordinate update: 0.0998328).
- **Root cause**: not established; a separate GNU defect in the
  `-total_linear` path with a velocity tie (the same input with an
  explicit `-total_linear` already failed before F3).
- **Severity**: **LOW**. **Effort**: **medium** (investigation).
### C42. quad4 nodal stress recovery: natural-coordinate bilinear interpolation (GNU) vs physical-coordinate linear least squares (Professional) (F4 T4, 2026-10-09) — RESOLVED 2026-10-12 (F4 T6f K21 WU1)

- **Resolution**: physical-coordinate linear fit per element for the 2x2
  quad4/quad9 (`miscel.cc` `recovery_fit_factor()`); `axisym_quad4_ring1`
  sigzz 10759.2155 = Professional. The `cd_method` flip of the F4 T4
  prototype was first avoided by gating the fit to non-convected stress
  dofs (`stress_recovery_lagrange`); WU1b (2026-10-12) removed the gate:
  the old `cd_method` was ill-posed (`-ra 1 4 -ra` is a node list, rigid
  rotation, target met by chance) and was rewritten as a well-posed
  shear; the convected stress path is C72.

- **Symptom** (F4 T4 investigation, after the K20 fix): on rectangles in
  plane analyses both programs agree; on distorted quad4 and on
  axisymmetric rings the nodal stresses differ although the
  displacements and the integration-point stresses are equal.
  Distorted 4x4 axisymmetric patch `hg4d`: nodal stresses 3-7 % apart;
  Akin ring (`axisym2`, test `test-2026/axisym_quad4_ring1`): inner sigzz
  GNU 10760.09, Professional 10759.22 (disx equal to 1e-12).
- **Root cause**: `sri_stress_recovery_weight()` (`miscel.cc`) recovers
  the quad4 by the bilinear `1,xi,eta,xi*eta` interpolation of the 2x2
  Gauss values in the natural coordinates (identified on a rectangle,
  2026-09-13). The Professional fits `1,x,y` by uniform-weight least
  squares in the PHYSICAL coordinates of the points and evaluates it at
  the physical node (the two coincide on a rectangle up to the xy term).
- **Experiment** (variant v4 of the F4 T4 investigation, scratch build):
  the physical-coordinate fit reproduced the Professional `axisym2`
  sigzz (10759.2155) and moved the distorted `hg4d` nodal stresses
  towards the Professional, but changed the exit code of `cd_method`
  (validation-suite, pass -> fail), so it was not adopted with K20.
- **Severity**: **LOW** (post-processing of the nodal stress field only;
  the solution is unchanged). **Effort**: **medium** (the per-element
  physical fit, plus the `cd_method` analysis).

### C43. Memory hogs of the default Bi-CG solver (F4 T7, 2026-10-09) — memory RESOLVED; solver speed RESOLVED (F4 T9, 2026-10-10)

- **Symptom**: five Professional `other` inputs (`force11`, `large1`,
  `ground19_water_under_dam`, `mesh_activate1`,
  `foundation_consolidation_settlement`) need more than 4 GB with the GNU
  (bad_alloc under the cap, up to 11.9 GB RSS under a 12 GB cap) while
  the Professional runs them in 0.07-1.3 GB.
- **Root cause A** (`so.cc` `solve()`): since `5b7bb8b` every solve
  allocated and zero-filled a dense `n x n` matrix `mat_dense` that was
  never read (its `dgesv_` reader was a dead branch). **Resolved** in
  F4 T7 A: removed; no result change.
- **Root cause B**: the band LU workspace of the Bi-CG retry was allocated
  and filled on every solve with the raw node-number band. **Resolved** in
  F4 T7 B: built lazily in `solve_band_retry()` after a failure, exact
  band, Cuthill-McKee ordering when narrower; round-off changes in the
  retried solves only.
- **Root cause C** (`mesh_activate1`): `control_mesh_macro` on the
  `control_timestep` index added a mesh copy per step. **Resolved** in
  F4 T7 C (C44).
- **Measured** (omen, 12 GB cap, old -> new, Professional): `force11`
  bad_alloc 7.8 GB -> 0.27 GB (Pro 0.27 GB); `large1` bad_alloc -> rc 0,
  0.65 GB, 58 s (Pro 1.3 GB, 9 s); `ground19` 5.2 -> 0.12 GB (Pro 0.17);
  `mesh_activate1` 11.9 GB bad_alloc -> 0.035 GB, 29 s (Pro 0.07 GB, 26 s);
  `foundation_consolidation_settlement` bad_alloc -> 1.5 GB, timeout 600 s
  (Pro timeout too). Table: `manual-developer/solver_memory.md`.
- **Residual (solver speed)** after F4 T7: `force11` (one 3D solve)
  did not converge with the Bi-CG within 600 s (Pro PARDISO 13 s);
  `foundation_consolidation_settlement` breaks the Bi-CG down on every
  solve and runs the band LU retry (1.5 GB).
- **F4 T9 (2026-10-10, owner decisions of the same day)**. Findings: the
  Professional default solver is PARDISO, and the Professional Bi-CG does
  not converge on `force11` either; the GNU `-matrix_pardiso` fell back to
  the Bi-CG; the linked SuperLU 6.0.1 route crashed (use-after-free in
  `so_suplu.c`); the Bi-CG products were element by element; the nodal
  stress recovery re-solved a 4x4 least-squares system 43.7 M times on
  `large1`. Changes: `681dc83` SuperLU use-after-free and new[]/free
  mismatch; `789f8bf` the same db-pointer-into-PUT use-after-free in
  `interface.cc` `interface_convert()`; `acfac40` recovery factor table
  (bit-identical); `3349515` `-matrix_pardiso` -> SuperLU with Bi-CG
  fallback and memory guard (GNU default stays the Bi-CG: SuperLU does
  not scale in 3D, `large1` 30^3 > 4 GB); `b7009dd` CSR operator for the
  CG/Bi-CG products (~5x per iteration in 3D). C12/C13 `bicg_stop`
  semantics unchanged. `force11` with its own `solver -matrix_pardiso` now
  finishes in 15 s (0.41 GB; target miss C47); `large1` 60 -> 24 s;
  corpus -32 % (tests finished on both).
  Measurements: `manual-developer/solver_memory.md` (F4 T9 table).
  Remaining: `foundation_consolidation_settlement` (default Bi-CG,
  breakdown + band retry on every solve; the Professional times out too).

### C44. One-shot mesh records re-applied on every time step (F4 T7, 2026-10-09) — RESOLVED

- **Symptom**: `control_mesh_macro`, `_copy`, `_mirror`, `_switch` on the
  same index as a multi-step `control_timestep` were applied on every
  step (`mesh_activate1` 202 -> 4040 nodes in 20 steps; copy doubled the
  mesh per step; switch swapped the axes back).
- **Fix**: `top.cc` `step_start_control_entry` / `first_of_control`: run
  them on the first step of the index (Professional probes: once per
  index). Tests `mesh_macro_timestep1`, `mesh_switch_timestep1`.

### C45. `control_mesh_copy` / `control_mesh_mirror` after the first time step stop with a `node_dof_start_refined` error (F4 T8, 2026-10-10) — RESOLVED

- **Symptom** (F4 T7 probes): a copy or mirror on an index after a
  `control_timestep` index stopped with "Error detected for data item :
  node_dof_start_refined / record : 8" (rc 1); the Professional runs it.
  Also on index 1 without an earlier time step.
- **Root cause**: `mesh.cc` `mesh_copy()` / `mesh_mirror()` copied only
  `NODE_DOF` to the new nodes; `renumber()` reads `NODE_DOF_START_REFINED`
  of every node. With that fixed, `create_element()` reset the
  integration-point state of the duplicates (1 % off the Professional on
  a loaded block).
- **Fix** `0ca144c`: `mesh_duplicate_node_data()` (all node-class items,
  buffered PUT) and `mesh_duplicate_element_state()` (`ELEMENT_DOF`,
  `ELEMENT_DOF_INITIALISED`); element numbers `old + max + 1` (Pro).
  Loaded copy/mirror probes = Professional to 4e-10. Tests
  `mesh_copy_timestep1`, `mesh_mirror_timestep1`.

### C46. `step_start()` mesh-operation residuals vs the Professional (F4 T7; studied in F4 T8, 2026-10-10) — CLOSED 2026-11-29 (every sub-item resolved or decided)

- **C46a order — RESOLVED** `e730052`: Professional order on one index
  (pairwise probes, record order irrelevant): macro, copy, move, switch,
  mirror (GNU was switch, move, mirror, copy). Test `mesh_order_timestep1`.
- **C46b `control_mesh_move` — RESOLVED in the GNU; deliberate divergence**
  `c21b62e`: the Professional does not move the nodes; it sets
  `node_start_refined` to the moved current coordinates, once per index.
  Manual 6.217: the mesh is moved. The GNU moves node and
  `node_start_refined`, now once per index (was every step). Owner
  decision 2026-10-10: keep the GNU (DIVERGENCES C46b, class A).
- **C46c `control_mesh_rotate` — RESOLVED 2026-11-29 (class B triage round
  3, `odd/tasks/c46c-rotate3d.md`)**: owner "¿no es más fácil lanzar
  internamente un problema 3D ...?". The 2D run writes a complete 3D input
  (`<base>_rotate3d.dat`, rotate3d.cc) and the program is re-executed on
  it: swept mesh and rotated `node_dof` = Professional `rotate1` (14 nodes,
  5 prism6, 5e-11), integration points from the 2D points (with
  `element_dof_initialised`), translated `bounda_dof` (geometry ->
  `geometry_list`, radial -> `bounda_dof_cylindrical`, cut-plane symmetry),
  `force_gravity`, edge / volume loads; `area.cc` gained the prism6 faces.
  An untranslated record stops with an error naming it. DIVERGENCES
  C46c-ROTATE-SWEEP (class D). Earlier text: the F4 T7 probe was an invalid
  input. Valid probe = the Professional example `test/other/rotate1.dat`
  (2D axisymmetric, swept 180 degrees into 5 prism6): Professional 14
  nodes / 5 prism6; GNU rc 1 ("Length too small of : node"). The GNU has
  no run-time 2D -> 3D conversion, its `mesh_rotate_3d` makes one
  90-degree copy, and it reads `control_mesh_rotate_angle` as a 2D
  rotation instead of the sweep angle. Effort **large**. DIVERGENCES C46c
  (class B). Neither rotate record is guarded once per control yet.
  Owner decision 2026-10-10: BACKLOG item, not scheduled.
- **C46d `mesh_activate1` — RESOLVED** `7aeac4a` + `bc2235e`:
  `mesh_activate_gravity_time` read index 0 only (the input uses 10: full
  gravity from the first step, final vely 0), no bottom-to-top
  interpolation, default method1, a method-2 element got full gravity on
  the reduced stiffness, and the reduced stiffness scaled the assembled
  matrix only (inconsistent Newton). Its target names node 5: the macro
  numbering was transposed (x slowest) vs the Professional (x fastest).
  Now final vely/veliy/sigyy = Pro to 3e-4 and the target passes. Residual
  (partly activated element loaded uniformly): DIVERGENCES C46d (class B).
  Tests `mesh_activate_gravity_time1`, `mesh_macro_numbering1/2`.
  **Closed 2026-11-26 (class B triage round 3)**: the residual is gone
  (column = Professional to 3e-12); `-method1`, which the GNU ignored, now
  takes the element out of the calculation before its start time
  (Professional); test `mesh_activate_gravity_method1`. Residuals:
  DIVERGENCES METHOD1-VELI-ACTIVATION and STRESS-RECOVERY-BIRTH (class B).
  **STRESS-RECOVERY-BIRTH closed 2026-12-06 (= Professional)**: owner
  "si". Probes (scratch srb): `-method1` column with
  `materi_strain_total` front node sigyy GNU -2.625, Professional -2.5;
  `group_time` pair (upper quad4 born after t 1) middle node -1.25 vs -1.
  Cause: the incremental lumped recovery adds the born element's weight to
  the denominator while the old nodal value is the lower elements' one.
  Fix: `group.cc` `element_recovery_birth()`; the born element has past
  nodal stress 0 (`general.cc`) and assembles its whole stress
  (`materi.cc`). Tests `mesh_activate_gravity_method1_strain_total1`,
  `group_time_stress_recovery1` (RED on the base). Differential on the 532
  `materi_strain_total` inputs: identical. Switching every case to the
  absolute recovery was measured and rejected for now (16 inputs change,
  no Professional oracle): residual DIVERGENCES STRESS-RECOVERY-INCREMENTAL.
  **STRESS-RECOVERY-INCREMENTAL deaths = Professional 2026-12-06**: owner
  "si, venga". Probes (scratch sri): stacked pair with the upper quad4
  dead after t 1, middle node sigyy GNU 0, Professional -0.5; three quad4
  with the upper one dead, nodes 4 / 5 differ. Cause: the old nodal value
  keeps the dead element's weight. Fix: `group.cc` `node_recovery_death()`;
  the surviving elements assemble that node with the absolute form in the
  death step (`general.cc`, `materi.cc`). Tests
  `group_time_stress_recovery_death1`, `_death2` (RED on the base).
  Updated geometry measured = Professional. Differential on the 12
  `group_time` inputs: only the new tests.
  **STRESS-RECOVERY-INCREMENTAL closed = Professional 2026-12-06**: the
  absolute recovery is now used with `materi_strain_total` too
  (`general.cc` `stress_recovery_absolute = 1`). A/B over the 727
  `materi_strain_total` inputs: 29 change beyond 1e-6. Professional
  oracle (GNU-dialect inputs converted): `mohrcou2` (nodal sigxx 0, GNU
  -10) and `update1` identical, four inputs closer, none further, the
  rest unchanged or rejected by the Professional. Test
  `stress_recovery_strain_total1` (RED on the base); `materi_direct_wall`
  retargeted.
  **METHOD1-VELI-ACTIVATION closed 2026-12-06 (= Professional)**: owner
  "sigamos". Probes (scratch mva, three quad4, exact coordinates, dt 0.01
  .. 0.25): the Professional takes an element in when the end of the step
  is strictly after its start time, no tolerance (0.1 > 0.3*1/3: in;
  0.25 = 0.25: out); the GNU 1e-10 tolerance kept it out one step. Fix:
  `mesh.cc` `mesh_activate_gravity_in_calculation()` strict. Tests
  `mesh_activate_gravity_method1_step_end1` (RED on the base), `_end2`,
  `mesh_activate_gravity_method1` node 11 veliy = Professional. Differential
  on the 6 `-method1` inputs: the two other changed ones move nearer the
  Professional. New class B rows METHOD1-MACRO-ROUNDING (macro coordinate
  round-off) and STRAIN-RECOVERY-BIRTH (nodal total strain at a birth).
  **STRAIN-RECOVERY-BIRTH closed 2026-12-06 (= Professional)**: owner
  "venga, vamos con ello". Probes (scratch stb): birth pair eptyy / epeyy
  GNU -1.25e-3, Professional -1e-3; death pair GNU 0, Professional -5e-4.
  Fix: the strain blocks of `materi.cc` and their lumped term in
  `general.cc` take the absolute form at a birth / death, like the stress
  (per-model plastic strains: 0 at a birth, `old_epp` at a death). Tests
  `group_time_strain_recovery_birth1`, `_death1`, `_plasti1` (RED on the
  base). Differential on the 18 `group_time` / `-method1` inputs: the four
  with strains and a birth or death now = Professional in the strains.
  New class B row EMPTY-NODE-VELI (dead-group nodes: Professional keeps
  the integrated velocity, GNU zeroes it).
  **EMPTY-NODE-VELI closed 2026-12-06 (= Professional)**: owner
  "adelante". `bounda.cc` `node_dof_empty_apply()` keeps the integrated
  velocity of a dormant node like the displacement. Targets added to
  `group_time_stress_recovery_death1` (node 5 veliy -2e-3) and `_death2`
  (node 7 -5.285068397865e-3), RED on the base. Differential on the 13
  inputs with `materi_velocity_integrated` and inactive elements: only the
  three death tests change.
  **METHOD1-MACRO-ROUNDING closed 2026-12-06 (= Professional)**: owner
  "empecemos por las que dependen de medir en el Pro". The same macro
  columns written with explicit 17-digit coordinates for six candidate
  formulas (scratch mmr): only `(centre - L/2) + i*(L/(n-1))` matches the
  Professional `veliy` in all four `-method1` columns. `macro.cc` uses it.
  Tests `mesh_activate_gravity_method1_macro1` (new) and two targets in
  `mesh_activate_gravity_method1` (RED on the base). Differential on the
  50 macro inputs: round-off only, `beam3d` 1.6e-5 (ill-conditioned).
  **C50-MULTIGROUP-SIDE1 closed 2026-12-06 (= Professional)**: 34
  Professional probes (scratch c50): with a group list side 1 is the
  duplicates, except when the lowest-numbered sharing volume belongs to a
  listed group whose first position in the list is > 0 (then the
  originals). `interface.cc` pre-pass. Tests
  `interface_convert_2d_group_order1`, `_3d_group_order1` (RED on the
  base). Differential on the 7 inputs with a group list: only the two new
  tests change.
  **ELEMENT-INTPNT-DOF-ZERO-RECORD closed 2026-12-06 (= Professional)**:
  the Professional fills the interface record (per interface point: mean
  velocity of the pair, interface stress / strain in global axes) and
  writes element_dof and the average from it; it writes no record for a
  -empty element. `miscel.cc` `element_dof_interface_set()`,
  `groundfl.cc` `group_type_only_empty()`. Tests
  `element_intpnt_dof_interface2d1`, `_interface3d1`, `_empty1` (RED on
  the base). Differential on 89 inputs: only these records change.
  Observed, not filed: the Professional `-quad6` interface gives 0 stress
  at its third point (probe zr/q2).
  **K14 closed 2026-12-06 (= Professional)**: the von Wolffersdorff hyhis
  slots measured on the Professional `test/other/hypo1/2/3/4/6/10`
  (scratch k14). `hyhis2` = Mohr angle of the midpoint stress of the last
  substep, `hyhis3` = |M| with the intergranular factors (the kernel left
  re there), `hyhis6` = 1 - re, `hyhis7` = |delta|/R clamped at 1 (also
  for the Niemunis visco law). `hypo.c` `sigma_` + `hypoplas.cc`. Tests
  `hypo_wolff_history_slots1/2/3`, `hypo_niemunis_history_slots1` (RED on
  the base). Differential on the 45 hypoplasticity inputs: only these
  four slots change, the `materi_history_variables` layout is unchanged.
  Projecting delta onto |delta| = R was tried and rejected: `hypo2` moves
  away from the Professional, and both programs converge as dt goes to 0
  (sigxx -0.17365). Residuals are those of the class A rows
  HYHIS1-SUBSTEP (substep) and K14b (stress path).
  **C84-REFUSE closed 2026-12-06 (= Professional)**: probes in scratch
  c84. A contact spring adds its nodal force like a spring2 (coincident
  springs on the section cancel). An interface element counts on its side
  with no force (an interface 0.2 thick on the section gives half the
  load). Bars in 2D/3D and hex64 are refused as elements by both
  programs, and the Professional also refuses a single-node
  `-contact_spring`. `calcul_force.cc`. Tests
  `post_element_force_2d_contact_spring1/2`, `_3d_contact_spring1`,
  `_2d_interface1/2` (RED on the base). Differential on 56
  post_element_force inputs: only the new tests change.
- **C46e `control_mesh_switch`** `fb834c6`: two entries are a swap
  (manual 6.244, Professional: `-x -y` swaps; GNU read them as the axis
  order). The Professional leaves `node_start_refined` unswitched; the
  GNU switches it (manual 6.244). Owner decision 2026-10-10: keep the GNU
  (DIVERGENCES C46e, class A). Test `mesh_switch_pair1`.
- **Severity**: **LOW** (C46b/C46e decided 2026-10-10; C46c, the last
  open part, resolved and decided class D 2026-11-29, `bd1dbb0`: nothing
  open).

### C47. `force11` 3D section moment 0.65 % off the Professional (F4 T9, 2026-10-10) — RESOLVED 2026-10-11 (F4 T12)

- **Corpus**: Professional `other/force11` (circular ring, `post_calcul
  -materi_stress -force`, `solver -matrix_pardiso`).
- **Symptom**: since `-matrix_pardiso` is solved with SuperLU (F4 T9) the
  run finishes in ~10 s, with rc 1: `node_dof_calcul 1 -mom1y_sig`
  5.80223 vs target 5.76474 +- 0.01 (Professional 5.76460; `nory_sig`
  and `shey_sig` targets met: -0.2 shear). Before, the Bi-CG did not
  finish, so the difference was hidden.
- **Root cause**: `mesh.cc` `mesh_extrude()`, quad9 -> hex27 branch: the
  inner planes (layer mid-planes and the layer tops below z1) were
  fresh per-element node blocks, so neighbouring hex27 were connected
  only at z0 and z1 (15600 nodes vs Professional 12000; planes
  2400/3600/3600/3600/2400 vs 2400 each; the ring 7.9x too soft). The
  section moment is equilibrium-based, so it was only 0.65 % off.
- **Fix** (F4 T12, `24301c8`): plane q (1..2nq-1) of source node inod is
  node `next_node + (q-1)*nbase + inod`, created once and shared. After:
  `force11` rc 0, `mom1y_sig` 5.764609 (Professional 5.764612), every
  nodal displacement = Professional to 5.5e-7 (relative to the field
  maximum), section forces within 2e-4. Test
  `extrude_quad9_shared_nodes1` (RED old GNU: rc 1, 84 nodes; GREEN: 75
  nodes, displacements = Professional). Residual: hex27 nodal stresses
  (C57).
- **Severity**: **LOW** (resolved). **Effort**: cheap.

### C57. hex27 nodal stress recovery and `post_point` interpolation differ from the Professional (F4 T12, 2026-10-11) — RESOLVED 2026-10-13 (recovery by C70; `post_point` by F4 T6f C57; curved-element location -> C78)

- **Corpus**: Professional `other/force11` (after the C47 fix), test
  `extrude_quad9_shared_nodes1`.
- **Symptom**: with nodal displacements equal to the Professional (5.5e-7)
  the `force11` hex27 nodal stresses differ by up to 3.38 % of the field
  maximum for sigxx/sigyy/sigzz (sigxy 0.9 %). The largest differences
  are at the loaded points (x 0, y +-50.1, every z plane: sigxx -816.80
  vs -789.09, +3.5 %); over the nodes the ratio GNU/Professional spans
  0.987..1.035 with mean 1.0001. Second symptom (same test family):
  a `post_point` placed exactly on a hex27 node returns an interpolated
  displacement that is not the nodal value (`extrude_quad9_shared_nodes1`
  draft, point (2, 1, 0.5): disy -3.51050e-5 vs nodal -3.51802e-5 =
  Professional post_point value).
- **Root cause**: not investigated (Gauss-to-node stress recovery for
  hex27, cf. C42 for quad4; hex27 shape functions / point location in
  `post_point`).
- **Update 2026-10-13 (F4 T6f C70)**: the nodal stress part is RESOLVED:
  the Professional fits the hex27 points in physical coordinates (C70);
  `force11` nodal sigxx/sigyy/sigzz/sigxy now = Professional to 7e-7 of
  the field maximum (before 3.38 %). Open: the `post_point` part.
- **Investigation 2026-10-13 (F4 T6f C57)**: the
  `post_point` part is a GNU extrusion defect, not an interpolation
  one. The quad9 -> hex27 branch of `mesh_extrude()` (`mesh.cc`, the
  shared-plane node loop added by C47 in `24301c8`) writes `NODE` with
  the plane z but copies every other node-class item, including
  `NODE_START_REFINED`, from the source node: the 45 mid / inner plane
  nodes of the witness keep z = 0 in `node_start_refined` (the linear
  branch sets it explicitly). `point_el()` reads `NODE_START_REFINED`, so
  it locates the point in a collapsed element: GNU (2, 1, 0.5) disy
  -3.51050e-5, (1, 0.5, 0.5) -1.13556e-5, (0.5, 0.5, 0.5) -3.25367e-6;
  the exact hex27 interpolation of the GNU nodal dofs gives -3.518023e-5,
  -1.165094e-5, -3.574477e-6 = Professional post_point to 1e-14.
- **Fix** (F4 T6f C57, `cf37de3`): the quad9 branch rewrites
  `NODE_START_REFINED` of every new plane node with `coords[2] = zz`, as
  the linear branch does. The other node-creating mesh branches (mirror,
  copy, rotate 2d/3d, move, switch, convert_quad8/hex20, linear extrude)
  already transform it (checked). Test `test-2026/post_point_extrude_hex27_1`
  (four post points, Professional targets, absolute 1e-11): RED on HEAD
  `8b36a34` rc 1 (disy -3.51050e-5 / -1.13556e-5 / -3.25367e-6 /
  -1.78447e-5), GREEN rc 0 (-3.5180218e-5 / -1.1650940e-5 / -3.5744774e-6
  / -1.8052922e-5; the first point is 9.6e-12 off because the
  `point_el` descent stops about 1e-8 iso short).
  Corpus A/B omen `c57_runs` (958 runs): no classification change; 878
  of 882 non-timeout `.dbs` identical (masking `time_calculation` /
  `time_at_start`); `force11` and `extrude_quad9_shared_nodes1` differ
  only in `node_start_refined` (7200 / 45 inner-plane nodes, now = `node`;
  every result record identical), the new test, and `bicg_csr_threads1`
  (2-thread round-off).
- **Second finding (curved elements, -> C78, deliberate divergence)**: on a curved
  quad9 (2D) and a distorted hex27 the GNU `post_point` is the exact
  isoparametric interpolation (2e-12 / 2e-8 of the nodal dofs; the
  descent stops ~1e-8 short), while the Professional 02-08-2026 locates
  the point with the CORNER nodes only (bilinear / trilinear inversion,
  iso within ~3e-6) and then interpolates with the full quadratic shape
  functions: a `post_point` on the quad9 centre node returns velx
  9.437e-7 for a nodal 1.898e-7. The GNU is analytically right there.
- **Severity**: **LOW** (resolved). **Effort**: cheap.

### C58. `control_restart`: element history records outside the integration-point dofs not verified (F4 T6c, 2026-10-11) — RESOLVED 2026-11-30

- **Resolution (2026-11-30)**: probes vs the Professional 02-08-2026. Contact spring: the force history is kept by both (-0.867347 / 0.340237 after a restart, fresh -0.357143 / 0.192308), pinned by `test-2026/control_restart_contact_spring_history1`. Damage: the Professional resets the whole damage state (restart = fresh run, sigxx 3852657.68538, dam 0.451188363906); the GNU reset the damage but kept `element_intpnt_materi_stress_effective`, so the stress was three times the fresh value (11557973.0561; also with `materi_damage` and no damage law). `restart.cc` now zeroes that record with the integration-point state; `test-2026/control_restart_damage1` (RED rc 1 before). Tendon: the Professional has no tendons (`tendon`, `tendon_elasti` unknown); the GNU keeps the tendon strain/stress, as the truss force. `number_timesteps`: the Professional counts the steps of the last `control_timestep` index (5 after 10 + 5 steps with or without a restart), so it is not a restart reset; the missing step counters are C156.

- **Status (2026-10-17, `ef9af63`)**: restart probes vs the Professional
  02-08-2026: the interface history (normal/shear -1.5 / 1.5 after the
  restart, -0.5 / 0.5 in a fresh run) and the spring history (0.15 vs
  0.05, `-total_linear` and `-updated`) are KEPT by both programs, so
  nothing is reset; pinned by `test-2026/control_restart_interface_history1`
  and `_spring_history1`. Deferred: contact-spring, tendon and damage
  effective-stress probes, and the `number_timesteps` record (output
  only: the Professional sets it to 0 on a restart, the GNU has no such
  record).

- **Context**: F4 T6c made `control_restart -yes` rebuild the
  integration-point state (`restart.cc` clears `ELEMENT_DOF_INITIALISED`;
  the Professional deletes `element_dof` / `element_intpnt_dof`), tests
  `test-2026/control_restart_reset_ip1/2`.
- **Verified** (probes, Professional 02-08-2026): `element_truss_force`
  is kept by both binaries (1.5 after restart); the undrained pressure
  (`element_intpnt_materi_undrained_pressure`) = Professional (-9.75297).
- **Not verified**: interface IP strain/stress/tension status and
  `element_interface_strain_normal`, `element_contactspring_force`,
  `element_spring_strain`, `element_tendon_strain/_stress`,
  `element_intpnt_materi_stress_effective` (damage). Each is read back as
  history from VERSION_NORMAL and is not reset by `restart()`.
- **`number_timesteps`**: the Professional sets it to 0 on a restart
  (`number_timesteps_total` kept); the GNU has no such record.
- **Next**: one restart probe per family vs the Professional; reset the
  records the Professional deletes.
- **Docs**: `manual-user/` and `manual-developer/control_restart.md`,
  DIVERGENCES C58.

### C59. `group_truss_memory` / `materi_displacement` input errors of the Professional (F4 T6d, 2026-10-11) — RESOLVED 2026-10-11 (F4 T6d)

- **Resolution** (owner decision 2026-10-11): `truss.cc` stops with an
  input error naming both records for an explicit `-updated` /
  `-updated_linear` with `materi_displacement` and for `-total` /
  `-total_linear` without it; `check_error -no` skips both checks (as the
  Professional). sfnet `truss5` adapted (external copy
  `external-downloads/sfnet/extracted/test/truss5.dat` and the omen
  corpus): `-updated` dropped, default `-total_linear`, target = the
  Professional run of the adapted input (node 1 rhside vely -93.8). The
  copy `test/truss5.dat` inside `validation-suite/test.zip` is NOT
  rewritten (archive) and still holds the original. No other corpus input
  hits either check. Tests: `test-2026/truss_memory_updated_displacement_error1`,
  `truss_memory_total_velocity_error1` (expected error).

Original report:


- **Professional 02-08-2026**: `-updated` (or `-updated_linear`) with
  `materi_displacement` stops with "materi_displacement should not be
  initialised"; `-total` / `-total_linear` without it stops with
  "materi_displacement should be initialised" (both suppressible with
  `check_error -no`). The GNU accepts every combination.
- **Owner request** (2026-10-11): make `-updated`/`-updated_linear` +
  `materi_displacement` an input error. Corpus check before adding it:
  sfnet `truss5` (and its copy `test/truss5.dat` in
  `validation-suite/test.zip`) uses exactly that combination (the GNU runs
  it rc 0, the Professional stops). test-2014 `gen1`, `hreltime`, sfnet
  `genera1/2` use `-updated_without_rotation` (another type). No hit in
  test-2026 or the Professional test tree.
- **Next**: owner decision on `truss5`; then the error with a GNU message
  naming both records, plus an expected-error test.
- **Docs**: `manual-user/` and `manual-developer/group_truss_memory.md`,
  DIVERGENCES TRUSS-MEM-ERR.

### C48. Interface tension status written from the wrong buffer (F4 T9, 2026-10-10) — RESOLVED 2026-10-10 (F4 T10)

- **Found by**: the F4 T9 ASan runs on the Professional
  `interface_bar2_hex8`, `interface_bar3_quad8`, `interface_quad8_hex20`
  (stack-buffer-overflow READ in `db()` from `interface_element()`,
  `interface.cc` ~1031), once the `interface_convert()` use-after-free was
  fixed.
- **Root cause**: `element_interface_intpnt_materi_tension_status` is an
  INTEGER record; `interface_element()` fills a `double` buffer allocated
  with `get_new_int()` (released with `free()`, also `rec_stress` /
  `rec_strain`) and PUTs it with `idum[1]` as the integer array and length
  `n_intpnt`: the stored status values are read from the stack (garbage).
- **Fix**: fill a `long int` array and PUT it as integers; release the
  three buffers with `delete[]`. Changes that output record, so it needs
  its own A/B.
- **Severity**: **LOW** (status output only; stresses and strains are
  written correctly). **Effort**: **cheap**.
- **Resolution** (F4 T10, commit `c06fa2d`): `long int` status array
  (`-CLOSED` / `-OPENED`) PUT as integers, buffers released with
  `delete[]`. The record is print-only (nothing reads it back), so only
  that output changes. Values equal to the Professional 02-08-2026 on its
  20 `interface*` inputs (all `-closed`; `interface_bar2_hex8` differs by
  element numbering, see C50) and on the new
  `test-2026/interface_tension_status1` (`-opened` case). Two GNU runs give
  byte-identical `.dbs`.

### C50. `interface_bar2_hex8`: extruded + converted interface mesh differs from the Professional (F4 T10, 2026-10-10) — RESOLVED 2026-11-26 (mesh F5 T4 U5a; `control_mesh_convert` = Professional, class B triage round 3)

- **Found by**: the F4 T10 tension-status sweep (Professional `test/other`).
- **Symptom**: after `control_mesh_extrude` (`_n 2 2`) and
  `control_mesh_convert` of a 3D `-bar2` interface the GNU final mesh holds
  element 3 as a `-quad4` (with interface output records of 2 integration
  points) and `-hex8` elements 5-10 with interfaces 9 and 10; the
  Professional has `-hex8` elements 1-6 with interfaces 3 and 6. Both end
  rc 0 (target met).
- **Root cause**: not investigated.
- **Severity**: **LOW**. **Effort**: **medium** (unknown).
- **Resolution (F5 T4 U5a, 2026-11-08)**: `mesh_extrude()` kept the 2D
  nodes as an extra collapsed layer at z = 0 and the source `-bar2`
  (7 elements). Rewritten to manual 6.179 / 6.185 with the Professional
  numbering and node order: the same node numbers, element numbers and
  nodal dofs as the Professional (7.6e-12). Remaining (LOW, results
  equal): `interface_convert` writes the two converted interface hex8
  with the side nodes swapped (`20 19 21 22 4 3 9 10`, Professional
  `19 20 21 22 3 4 9 10`).
- **Resolution of the remainder (2026-11-26, class B triage round 3)**:
  the slot swap was one of three `interface_convert()` differences found
  by 14 Professional probes. (1) `control_mesh_convert_element_group`
  was inverted: the Professional gives the duplicates TO the listed
  groups and aborts when they lie on both or neither side; the GNU kept
  the originals there, so listing the +normal block left the interface
  inactive (stress 0, Professional -1.833333). (2) A 2D `-quad4`
  interface was reconverted on every later step into an 8-node `-hex8`
  (zero interface stress in every multi-step 2D run). (3) The swap of
  slots 0 and 1 twisted the quad face; the Professional keeps the record
  order and side 1 = the listed side or the lowest-numbered neighbour.
  All three aligned; the 14 probes now give the Professional
  connectivity and stress. Tests `interface_convert_*` (7).

### C49. The build uses `-O1` (F4 T9, 2026-10-10) — RESOLVED 2026-10-11 (F4 T13, default `-O2`)

- **Symptom**: `scripts/build_safe.sh` compiles with `-O1`. The F4 T9
  investigation measured about 25 % less run time with `-O2` on the
  solver-bound inputs.
- **To do**: find why `-O1` was chosen (history of `build_safe.sh` and of
  the makefile flags; numerical reproducibility, a past miscompilation, or
  the incremental-build corruption on the NAS) before changing it; then a
  full corpus A/B (`-O2` may change round-off).
- **Study (F4 T11, 2026-10-10; default NOT changed, owner decision)**:
  - **Why `-O1`**: no recorded reason. It comes from the 2026-08-02
    modernisation build command ([VALIDACION-2026-08-02.md](archive/VALIDACION-2026-08-02.md)) and was
    copied into `build_safe.sh` when it was created (`73f0e70`, an
    "anti-OOM WSL2" sequential build with a 4 GB `ulimit -v`). The
    upstream makefile Linux targets use `-O2`. No commit or document
    reports a miscompilation or a reproducibility problem at `-O2`;
    `0c2f5e0` (uninitialised `ddum3`) shows UB surfacing with a compiler
    change at `-O1`.
  - **Build** (local, clean, `build_safe.sh` + `TN_EXTRA_FLAGS`, which
    is appended after `-O1`): `-O1` 35 s / largest compiler process 137 MB,
    9 warnings; `-O2` 44 s / 149 MB, 22 warnings; `-O2
    -fno-strict-aliasing` 45 s / 151 MB; `-O3` 49 s / 158 MB, 33 warnings.
    Far below the 4 GB cap.
  - **Speed** (omen, one run at a time, 3 repetitions, medians):
    `large1` 23.4 / 16.9 / 22.2 / 16.2 s and `force11` 14.5 / 8.4 /
    14.0 / 7.7 s (O1 / O2 / O2 -fno-strict-aliasing / O3). Corpus wall
    on the tests finished by both (Pro other, 6 jobs) 731 -> 623 s (O2),
    695 s (O2 nsa), 593 s (O3); sfnet 221 -> 206 / 212 / 190 s. The gain
    comes almost entirely from type-based (strict) aliasing.
  - **Results**: every `.dbs` of the tests finished by both builds is
    byte-identical to `-O1` (O2, O2 nsa, O3; the only difference is the
    2-thread `bicg_csr_threads1`, run-to-run round-off). Peak memory the
    same. Pro other `alternate1`, `cylinder_buckle` finish within the
    120 s timeout at O2/O3.
  - **Blockers**: at O2, O2 nsa and O3 the Pro `interface7`,
    `interface10`, `mesh_cut_2` and the vs `creset_iface` stop with a
    database error (`element_interface_strain_normal`,
    `control_mesh_cut_node_force`), and build_safe gives 177 OK / 4 FALLO
    (`creset_iface`, `bmom1`, `bmom_switch`, `bmom_truss`, `bmom_2d`:
    the cut distance column comes out 0). These are latent stack
    overflows of 1-element scratch buffers given to multi-value `db()` /
    array calls, the C48 class, which the `-O1` stack layout happens to
    tolerate: `print_beam_force_moment.cc` `array_distance(p1, p2, ddum,
    3)` with `ddum[1]`; `print_interface_stress.cc` reads 4 coordinates
    into `ddum[1]` (gcc -Warray-bounds at O2) and the per-intpnt
    `ELEMENT_INTERFACE_FORCE_NORM` / `_STRAIN_NORMAL` into scalars;
    `delete.cc` reads `CONTROL_MESH_CUT_NODE_FORCE` (up to 3 integers)
    into `idum[1]`; `top.cc` reads up to 3 values of
    `control_timestep_iterations_automatic` into an array of 2.
  - **Recommendation**: keep `-O1` for now. First fix this buffer class
    (audit of `db()` / array calls with `idum` / `ddum` scratch buffers,
    then the suite and the corpus under the ASan build), then move to
    `-O2` (not `-O3`: little extra gain, more warnings) with a full A/B.
    Expected gain about 28 % (`large1`) to 42 % (`force11`).
- **Resolution (F4 T13, 2026-10-11, owner decision 2026-10-10)**:
  - **Audit**: `scripts/audit_db_buffers.py` (rerunnable, exit 1 on a
    hit) cross-checks every `db()` read, `get_group_data()`, `array_*()`
    with a constant length and the `geometry()` / `msf_element_rule()`
    output arrays against `data_length` (`database.cc`) and the callee
    contracts. HEAD `dca225a`: 3450 calls, 45 hits at 34 call sites, all
    real or latent overflows, all fixed in `40ae7cd` (no false positive
    left after the script resolved struct members and prototype
    parameters); 38 run-time-record calls reviewed by hand (C54); 273
    unresolved buffers (pointers, array parameters, `&coord[inol*ndim]`).
    Contract and per-site table:
    `manual-developer/db_buffer_contract.md`.
  - **ASan + UBSan** (`-fsanitize=address,undefined -g -O1`): build_safe
    28 failing runs / 18 failed checks -> 1 run (`dofrhside`, C55) /
    1 check; corpus on omen (6 jobs, 360 s, `hard_rss_limit_mb=4000`)
    45 tests with an ASan report at 9 sites -> 2 tests (`dofrhside` C55,
    Pro `ground19_water_under_dam` C56). No UBSan report in either.
  - **`-O1` unchanged**: build_safe 187 OK / 0 FALLO, 226/226 runs; corpus
    `.dbs` identical to HEAD (only the 2-thread `bicg_csr_threads1`
    round-off).
  - **`-O2` A/B** (same sources): every `.dbs` finished by both builds
    byte-identical; `creset_iface`, `bmom*`, Pro `interface7`,
    `interface10`, `mesh_cut_2` run (they failed at `-O2` in F4 T11);
    Pro `alternate1`, `cylinder_buckle`, `ground11_nonsaturated` now
    finish inside the 120 s corpus timeout. build_safe at `-O2` 187 OK /
    0 FALLO, rc 0. Timing in `SEGUIMIENTO-CONVERGENCIA.md` (F4 T13 row).
  - `scripts/build_safe.sh` compiles with `-O2`; the sanitizer targets
    keep appending `-O1`.

### C54. Run-time record names read into a 1-value dummy without a type check (F4 T13, 2026-10-11) — RESOLVED 2026-10-17 (`8edaf3b`)

- **Resolution (F4 T6f LOW queue Q4)**: `post.cc` (`post_node`,
  `post_integrate`), `print_el.cc` and `repeat.cc` (`control_repeat_save`,
  `control_repeat_until_item`) check `db_type()` and stop with `Error: a
  DOUBLE PRECISION data item is required here, not the INTEGER item: <name>`.
  The `data.cc` and `calcul.cc` sites were already safe (type checks or
  internal DOUBLE records). Expected-error tests
  `test-2026/post_node_integer_item_error1`, `post_integrate_*`,
  `control_repeat_save_*`, `control_repeat_until_*` (RED rc 0 / endless
  repeat). DIVERGENCES C54-TYPE (class C: the Professional returns 0 for
  `post_node` / `post_integrate`).

- **Symptom**: the `scripts/audit_db_buffers.py --all` REVIEW list. Most
  run-time `db( data_item_name, ... )` reads dispatch on `db_type()` and
  give the matching buffer `DATA_ITEM_SIZE` values, but
  `post.cc` `post_integrate()` / `parallel_post_node()`, `print_el.cc`
  `print_element()`, `repeat.cc` (`control_repeat_save`,
  `control_repeat_until_item`), `data.cc` (arithmetic, spatial resets) and
  `calcul.cc` assume a DOUBLE record and pass `idum[1]` as the integer
  buffer. An input that names an INTEGER record there overflows `idum`.
- **To do**: check `db_type()` (error for an INTEGER record, or read it
  into a long buffer). No corpus input triggers it.
- **Severity**: LOW. **Effort**: cheap.

### C55. `print_unknownsrhside()` reads `node_rhside` with the wrong index (F4 T13, 2026-10-11) — RESOLVED 2026-10-11 (F4 T6a)

- **Symptom**: ASan heap-buffer-overflow READ in `print_un.cc:149`
  (test-2014 `dofrhside`, build_safe and corpus).
- **Cause**: `NODE_RHSIDE` holds `npuknwn` values per node
  (`data_length = npuknwn`) but the loop prints `node_rhside[iuknwn]`
  with `iuknwn = ipuknwn*nder`: the column is wrong for every principal
  unknown after the first when `nder > 1` and the last one reads past
  the record. The fix (`node_rhside[ipuknwn]`) changes the printed
  `*_rhside.N` files, so it needs its own verification (Professional
  `node_rhside` print).
- **Severity**: LOW (print only). **Effort**: cheap.
- **Status**: **RESOLVED 2026-10-11 (F4 T6a)**: `node_rhside[ipuknwn]`.
  Professional 02-08-2026 probe with `derivatives` (one quad4 pushed
  down): Pro `vely_rhside` -1.0416667 (bottom) / +1.0416667 (top),
  `sigyy_rhside` -2.0833333; old GNU 0 / 0 and 4.7e-310 in `disy`; new
  GNU = Pro (= old GNU without `derivatives`). Test
  `dof_rhside_derivatives1` (build_safe file check, RED old / GREEN new).

### C56. Parser tokens longer than `MCHAR`-1 overflow the input buffers (F4 T13, 2026-10-11) — RESOLVED 2026-10-11 (F4 T6a)

- **Symptom**: ASan stack-buffer-overflow (`strlen` in
  `input_skip_comment()`, `input.cc`) on the Professional
  `ground19_water_under_dam`: line 2 has a 141-character URL inside a
  comment; `cin >> str` (`char str[MCHAR]`, 100) writes past `str`
  into `str_tmp`. Results are fine at `-O1` and `-O2` by layout luck.
- **To do**: read tokens with a width limit or into `std::string`
  (11 `cin >> str` sites in `input.cc`) and decide between truncating
  inside comments and an error for an over-long data token.
- **Severity**: LOW. **Effort**: cheap.
- **Status**: **RESOLVED 2026-10-11 (F4 T6a)**: `input.cc`
  `input_word()` reads at most `MCHAR`-1 characters (`setw`) at all 16
  word reads of the parser (11 `cin`, include file, 2 `.run`, 2 gmsh); a
  longer word is split inside a comment (the parenthesis count sees
  every piece) and is an input error (`Word too long`) elsewhere. Tests
  `input_long_comment_word1` (rc 0) and `input_long_word_error1`
  (expected error; old GNU rc 139). Not converted: the two `cin >> str`
  reads of `range.cc` (outside the work unit; manual-developer
  `input_word_length.md`). **Closed 2026-10-12 (F4 T6f ranges)**:
  `range_scan()` reads every word through `input_read_string()` (bounded
  `input_word()`, defines, include files); no raw `cin` read is left in
  `range.cc`. Cosmetic note: the Professional manual calls the list
  `-ra 5 4 8 -ra` (mesh_activate_gravity_element) "a number range"; it
  is a list (manual pages `ranges.md`).

### C52. Post-solve material state pass for inertia models (`dynamic3`, F4 T5, 2026-10-10) — RESOLVED 2026-10-11 (F4 T6d)

- **Symptom**: with the ungated pass (TN_C35 prototype) Pro `dynamic3`
  (1D truss, `inertia_apply -yes`, prescribed acceleration 1.234,
  analytic disx 61.7) moved away from the Professional (worst relative
  difference 0.45 -> 0.74, disx).
- **Status**: gated off (`post_solve_state_pass_gated()`: inertia).
  Needed: a pass that updates the inertia terms consistently with the
  final iterate (acceleration/velocity history of the truss), then probes
  + full corpus A/B (widening criterion, C35).
- **F4 T6d attempt (2026-10-11)**: after the C11 fix the `dynamic3` gap
  was the truss memory default / sign, not the pass (c11 = Pro 60.44025,
  identical with the inertia gate removed). Widening the inertia gate
  alone (`top.cc`, materi_acceleration / inertia_apply checks removed) was
  NOT clean: full corpus A/B c59 20b5dc20 -> c52 b4f0f5eb (omen) test-2014
  `iface_gen`, `iface_gen_geom`, `iface_gen_method` exit 0 -> 1
  (interface elements + `inertia_apply -yes`: node 6 disy -0.1009 ->
  -7.417, vely 0.0007 -> 0.551; `iface_gen_quad9` 9 % node_dof, targets
  met); Pro other, sfnet, test-2026 without class change (`taylor3`
  4e-4). build_safe with c52: 223/226 runs. Not committed; the gate stays.
  Next: make the pass consistent for interface elements under inertia
  (or keep interfaces gated) before widening.
- **Root cause of the `iface_gen*` break (F4 T6d, 2026-10-11)**: not the
  pass but the interface Mohr-Coulomb history. `interface.cc` stored the
  ELASTIC trial `kt*gamma_total` in `ELEMENT_INTERFACE_FORCE_TANG`, so the
  friction force had no memory of the plastic slip and did not unload
  after a slip reversal; the one-iteration lag (C35) masked it.
  Quasi-static reversal probe: Professional 02-08-2026 4.000000083,
  analytic 4.0, GNU 5.0. Fixed (owner decision 2026-10-11): the history
  is the clamped force (`b318484`); test-2026
  `interface_mc_slip_reversal1`; test-2014 `iface_mc_slip`/`_1step`/
  `iface_mc_num` original targets restored ([CORPUS-STALE-TARGETS](archive/CORPUS-STALE-TARGETS.md) §6).
  The inertia part of the gate is removed in a separate work unit only
  if the full corpus A/B is clean.
- **Resolution (F4 T6d, 2026-10-11, `c276931`)**: inertia removed from
  `post_solve_state_pass_gated()` (`top.cc`; slide/contact stay gated,
  C53). RED/GREEN: test-2014 `iface_gen`, `iface_gen_geom`,
  `iface_gen_method` rc 1 with the gate removed and the old interface
  history (node 6 vely -1.70554), rc 0 with both changes. Full corpus A/B
  on omen (interface fix -> gate removed): no class or exit-code change
  except the `alternate1` timeout flake; .dbs differences only in inertia
  models (Pro other `taylor3` 4.1e-4, distance to the Professional
  unchanged: 0.2667 -> 0.2649 / 0.3907 -> 0.3926; test-2014 `iface_gen*`
  up to 0.15, targets met; the rest <= 1.3e-7). build_safe 214 OK /
  0 FALLO, runs 226/226. Remaining interface + inertia gap -> C61.
- **Severity**: LOW. **Effort**: medium.

### C76. `prism6` `group_integration_points -minimal` ignored (F4 T6f C75, 2026-10-13) — RESOLVED 2026-10-16 (F4 T6f C67 remainder + C76, `dc4a59a`)

- **Symptom**: with `group_integration_points -minimal` the Professional
  02-08-2026 integrates a prism6 with 2 points, the triangle centroid
  (1/3,1/3) at the two Gauss levels zeta = 1/2 +- 1/(2 sqrt 3)
  (`element_intpnt_npoint` 2, `element_intpnt_iso_coord`; manual 6.622:
  "-minimal ... number of nodes in the direction minus 1"). The GNU
  `pol()` (`polynom.cc`) reads the record but always uses its 6-point
  rule (C75).
- **Next step**: add the 2-point branch to `pol()`; measure how the
  Professional recovers 2 points to the 6 nodes (`recovery_fit_kind` in
  `miscel.cc` only accepts npoint 6 for prism6; a linear `1,x,y,z` fit
  is not defined on 2 points), then a dedicated test.
- **Severity**: LOW (non-default option). **Effort**: cheap/medium.
- **Resolved** (2026-10-16, `dc4a59a`): `pol()` honours `-minimal` with
  the Professional rule (centroid x the 2 Gauss levels, weight 1/4 each;
  a 20x2x2 elastic cantilever's Professional nodal displacements equal a
  2-point FE model to 1.5e-13). Recovery: per element
  `sum_g h_n(g) sig_g / sum_g h_n(g)` (Professional residual 5e-13; the
  linear fit is 6e-2 off), arithmetic mean (recovery kind 4,
  `miscel.cc`). Analytic check of the rule: 7 zero eigenvalues per
  element (1 spurious mode) but no global zero mode in any cantilever
  mesh tried; patch test exact; tip-load bending error -18.0 / -7.1 /
  -2.8 % (10x1x1 / 20x2x2 / 40x2x4) against -34.7 / -13.1 / -4.85 % of
  the 6-point rule, so the Professional rule is sound for an explicit
  under-integration option. The default stays the 6-point rule (C75;
  `pol()` now sets the prism6 default to `-maximal` before reading the
  record). Tests `test-2026/recovery_prism6_minimal1`,
  `prism6_minimal_cantilever1`.

### C75. `prism6` integration points differ from the Professional (F4 T6f C70, 2026-10-13) — DECIDED 2026-10-13 (deliberate divergence, class A)

- **Symptom**: the Professional 02-08-2026 `element_intpnt_coord` of a
  prism6 are the triangle CORNERS at the two Gauss levels zeta = 1/2 +-
  1/(2 sqrt 3) (element (0,0,0)-(1,0,1): points (0,0,0.2113),
  (1,0,0.2113), (0,1,0.2113), ...); the GNU `pol()` (`polynom.cc`, rule of
  2026-09-07) uses the interior degree-2 triangle points (2/3,1/6,1/6) at
  the same levels (only the zeta levels were checked then). On a
  distorted prism with a non-linear field the nodal sigzz differs by
  1.6 % of the scale (1.9247 vs 1.8713); with a field in the prism6 span
  `1,x,y,z,xz,yz` both are exact (`test-2026/recovery_prism6_linear1`).
- **Measured** (F4 T6f C75, 2026-10-13): the corner points x 2 Gauss
  levels are used by default, with `-normal`, `-maximal` and with
  `inertia_apply -yes`; `-minimal` uses 2 centroid points (C76). Weights
  1/12 each: the nodal displacements of a 20x2x2 prism6 cantilever (E 1,
  poisson 0.3, tip deflection prescribed) equal an independent corner-rule
  FE model to every printed digit (midspan node 11 disz -0.3121926845;
  GNU = interior rule, -0.3123428787). The element volume does not tell
  the rules apart (detJ is linear in the triangle). Manual 6.622 is silent
  on the triangle points of a prism. prism15 was not re-probed (its
  21-point rule was already measured equal to the Professional).
- **Accuracy**: both rules give a full-rank stiffness (6 rigid modes) and
  pass the patch test (internal forces equal to 1e-16 on a distorted
  prism). Cantilever 10x1x1, end load, triangles in xy, against Timoshenko
  -4031.2: corner (Professional) -56.0 / -26.0 / -9.95 %, interior (GNU)
  -34.7 / -13.1 / -4.85 % for meshes 10x1x1 / 20x2x2 / 40x2x4; triangles
  in xz: -80.0 / -51.2 / -21.8 % against -79.6 / -50.2 / -21.1 %. Prescribed
  tip deflection 20x2x2: reaction 3.357e-4 (corner) / 2.861e-4 (interior),
  analytic 2.481e-4. The vertex rule integrates L_i^2 as A/3 instead of
  A/6, which stiffens the element.
- **Decision** (project owner, 2026-10-13): keep the GNU interior rule as
  a deliberate divergence (DIVERGENCES class A row C75, SEGUIMIENTO
  Descarte). No code change. Probes: scratchpad `c75` of the session
  (`m/`, `beam/`, `rank.py`, `beam.py`, `beam2.py`, `gbeam.py`).
- **Severity**: closed (deliberate). **Effort**: -.

### C74. `validation_1` prints "Bi-CG iteration broke down" about 600 times (F4 T6f C72, 2026-10-13) — RESOLVED 2026-10-13 (F4 T6f C74, message part; solver part -> C77)

- **Symptom**: the GNU `validation_1` channel flow (`validation1_steady1`,
  quad4 with p- and h-refinement, `convection_apply -yes`, `inertia_apply
  -no`, t = 0..3, dt 0.01) printed "Error: the Bi-CG iteration broke down."
  plus "Probably you have a wrong input file" 599 times (599 of its 600
  solves). The run ended rc 0 with the correct steady velocity.
- **Cause**: `so_bicg.cc` Bi-CG breakdown test `|r1.r2| < 1e-16` or
  `|d2^T A d1| < 1e-16`, ABSOLUTE. Near the steady state `|r0|^2` is
  1e-12 .. 1e-8, and the test fires on healthy recurrences
  (`|r1.r2|/(|r1||r2|)` 1e-3 .. 1e-4, `|dAd|/(|d2||Ad1|)` 1e-2 .. 1e-4;
  493 events dAd, 66 r1.r2, 40 both). `so.cc` then re-solves with the
  direct band LU (`solve_band_retry`), exact: HEAD = SuperLU
  (-0.0571954 at t = 3). Not limited to validation_1: 38 of 956 corpus
  runs (Professional `test/other` 330, sfnet 197, test-2026 185,
  test-2014 244) printed it; largest ground11_phreatic_level 2983,
  ground11_nonsaturated 2492, sfnet ho_mech1 613, validation1_steady1
  599, stokes_group1/2 199, vajont_slope_fs 150.
- **Professional 02-08-2026**: default solver PARDISO (direct); with
  `solver -matrix_iterative_bicg` it prints no breakdown on validation_1
  either (same velocity).
- **Resolution** (owner decision 2026-10-13, option A): a breakdown that
  the LU retry solves prints ONE line per solve, "Warning: Bi-CG
  breakdown, system solved with the direct band LU"; the full error block
  (`solve_iterative_bicg_breakdown_report()`) is printed only when the LU
  retry fails too, or on the displacement-primary second solve (no
  retry); `solver_bicg_stop -no` keeps its partial-iterate warning. No
  numerical change: corpus A/B on omen (HEAD `46104a3` vs the fix, 957 runs, `c74b_runs`) has no classification change and 881 of the 882 non-timeout `.dbs` are identical after masking `time_calculation` / `time_at_start` (the other, `bicg_csr_threads1`, runs on 2 threads and differs between two HEAD runs at round-off); the runs with the error block drop from 38 (+ the new test) to 0 (`tslv_bsym` keeps its `solver_bicg_stop -no` warning). Test test-2026
  `bicg_breakdown_lu_retry1` (build_safe: rc 0, the warning, no "wrong
  input file"; old GNU: 9 error blocks).
- **Not done** (option B, -> C77): a scale-relative breakdown test.

### C78. `post_point` location in curved quad9 / hex27: the Professional uses the corner nodes only (F4 T6f C57, 2026-10-13) — DECIDED 2026-10-13 (deliberate divergence, class A)

- **Probes** (2026-10-13, Professional 02-08-2026): two curved quad9
  (2D, midside and centre nodes off the straight positions, 7 post
  points) and one randomly distorted hex27 (5 points); the nodal dofs of
  both binaries agree to 1e-12.
- **GNU**: exact isoparametric location (full quadratic map): the
  `post_point_dof` equals the exact interpolation of the nodal dofs to
  2e-12 (quad9) / 2e-8 (hex27, the descent stops about 1e-8 short); a
  post point on a node returns the nodal value.
- **Professional**: locates the point with the CORNER nodes only
  (bilinear / trilinear inversion) and interpolates with the full
  quadratic shape functions: its values match that model to about
  1e-6 relative; the iso coordinates backed out of its values sit
  within about 3e-6 of the exact corner inversion (its own iteration
  tolerance). A post point on the curved quad9 centre node: velx
  9.437e-7 vs nodal 1.898e-7; hex27 interior point disx -6.5709e-3
  vs -5.9265e-3 (11 %).
  Same family as TET10-PPOINT (tet10: Professional linear from the
  corners, deliberate divergence).
- **Decision** (project owner 2026-10-13): deliberate divergence, class
  A. The GNU keeps the exact isoparametric inversion (a post point on a
  node returns the nodal value); the Professional corner-node location
  is not adopted. Straight-edged elements with centred mid nodes agree
  in both codes.
- **Optional (LOW)**: the `point_el` finite-difference descent stops
  about 1e-8 iso units short; an analytic-Jacobian Newton polish (as in
  `mpc.cc` `mpc_weights_polish()`) would make post points exact to
  machine precision (prism15 1.000000261 vs 1.0, the C57 test point 1
  9.6e-12).
- **Severity**: LOW (decided). **Effort**: -.

### C77. Bi-CG scale-relative breakdown test and relative convergence floor (F4 T6f C74, 2026-10-13) — RESOLVED 2026-10-15 (F4 T6f C77; non-symmetric algorithm choice pending)

- **Symptom**: the Bi-CG breakdown test (`so_bicg.cc`, `|r1.r2|`,
  `|d2^T A d1| < 1e-16`) and the convergence floor (`bicg_error_minimum`
  1e-16, `eps_stop` 1e-16 on `|r|^2`) are absolute, so both depend on the
  scale of the right-hand side. On tiny systems the false breakdowns are
  rescued by the exact direct band LU retry (C74), at the cost of a band
  factorization per solve.
- **Measured** (scratch variant, 2026-10-13): a scale-relative test
  (`|r1.r2| < 1e-14 |r1||r2|`, `|dAd| < 1e-14 |d2||Ad1|`) removes every
  breakdown on validation_1 (600/600 solves converge, result equal to
  1e-7, -10 % wall) with no corpus classification change (956 runs), but
  the converged Bi-CG then stops on the absolute floor and is LESS
  accurate than the LU retry: examp16 `node_dof` vs SuperLU 0.43 % ->
  2.45 % (`post_line_dof` sigyy 5.3e-4 -> 5.8e-3); validation_1 with the
  inflow scaled by 1e-5, velx at t = 0.05: HEAD 9.77556e-7 = SuperLU
  9.77517e-7, variant 8.96098e-7 (8 %). A restart-on-breakdown variant
  failed (14671 restarts, 200 solves still broke down). The Professional
  Bi-CG shows the same floor behaviour (8.9888e-7 vs PARDISO
  9.77518e-7); its default solver is PARDISO.
- **Next step**: scale-relative breakdown test TOGETHER with a relative
  convergence floor (e.g. `||r||/||b||`, or `bicg_error_minimum` scaled
  by `|b|^2`), gated by a corpus A/B against a direct solver (SuperLU)
  on the 38 inputs that break down today; check the cost of the extra
  Bi-CG iterations against the saved LU factorizations.
- **Owner notes** (2026-10-13): the owner suggested a stagnation stop
  (relative improvement between iterations). Planned design: main
  criterion `||r||/||b|| < tol`; stagnation detection over a window of k
  iterations on the BEST residual, returning the best iterate (the Bi-CG
  residual is non-monotone); a floor of about `eps*||A||*||x||` instead
  of the absolute 1e-16; and a true-residual `b - Ax` check at the stop
  (the recursive residual drifts near machine precision).
- **Resolution** (owner decision 2026-10-15, fix `d567672`): main
  criterion `|r|^2 < bicg_error |r0|^2` (relative); the absolute
  `bicg_error_minimum` only when the user gives the record; round-off
  floor `100 eps |A| |x|`; scale-relative Bi-CG breakdown (1e-14); a floor
  or breakdown stop is kept when `|b-Ax|/|b| <= 1e-6`, otherwise SuperLU,
  then the band LU within a memory budget (clear error instead of
  bad_alloc). No stagnation window and no best-iterate return (prototype:
  a 10-iteration window raised the retries 26 -> 10958). The CG takes the
  same stop (measured safe: E15 1.4e-6 -> 4.0e-11 off SuperLU, +7 % wall).
  Evidence: 86 Bi-CG corpus inputs, retries 7378 -> 13, 19 inputs 10x
  closer to SuperLU, 0 farther; large meshes C23 91.9 -> 18.6 s, C36
  bad_alloc -> 83 s; omen A/B 965 runs, 63 of the 84 moved runs toward
  SuperLU (details: dev/solve_iterative_bicg, SEGUIMIENTO). Test
  `bicg_relative_stop1`. DIVERGENCES C77 -> class A.
- **Pending owner choice** (item 2 of the decision): BiCGStab measured
  9-13 % less solver time on the large meshes but 71 SuperLU retries
  (29 max_iter solves) and 2 inputs farther from SuperLU on the 86-input
  corpus (`tquad6_iface` 5e-8 -> 7.5e-3); GMRES(30) clearly worse (379
  max_iter solves, 4.8x products). The classical Bi-CG with the relative
  stop is kept until the owner decides.
- **Severity**: LOW. **Effort**: medium.

### C81. ILU / AMG preconditioning of the iterative solver (F6, owner 2026-10-15) — RESOLVED 2026-12-08 (`4bfed10`)

- **Context**: the CG / Bi-CG use only the symmetric Jacobi scaling
  `P = diag(A)^-1/2`. With the C77 relative stop the iteration counts
  grew (+66 % Bi-CG iterations on the 86 Bi-CG corpus inputs, CG E15 127
  -> 295).
- **Proposal**: an incomplete LU (ILU(0) / ILUT) or algebraic multigrid
  preconditioner on the assembled CSR operator (`so_bicg.cc`
  `bicg_csr_build()`), measured in the F6 profiling phase; it may also
  make BiCGStab robust enough to replace Bi-CG (C77 pending choice).
- **BiCGStab notes for the revisit** (C77 measurement, 2026-10-15): with
  Jacobi scaling only, BiCGStab stagnated on `distri3`, `bimet1` and
  `beam2d_2` and spent the full `max_iter = 10*n` before the direct
  retry; detect stagnation earlier so a hopeless solve reaches the
  direct retry sooner. On `tquad6_iface` it stopped at the round-off
  floor with a true residual below `BICG_FLOOR_ACCEPT` (1e-6) and the
  accepted iterate moved the result from 5e-8 to 7.5e-3 off SuperLU:
  review whether 1e-6 is too loose for interface systems.
- **Owner rationale** (2026-10-15): in large meshes with many steps even
  small per-solve gains compound.
- **Severity**: LOW (performance). **Effort**: medium/large.
- **Resolution (2026-12-08, `4bfed10`)**: build-time solver selection; `-matrix_amgcl` solves with AMGCL 1.5.1 (MIT, header-only) BiCGStab preconditioned by smoothed aggregation AMG on the assembled matrix, with the Bi-CG as fallback when it does not converge (`scripts/fetch_amgcl.sh`; DIVERGENCES SOLVER-AMGCL, class C). The default solver stays the Jacobi-scaled Bi-CG (Professional default, odd/tasks/f6-multithread.md L13); an ILU option for the default Bi-CG was not added.

### C73. Convection of the integration-point state of history materials (F4 T6f C72, 2026-10-13) — RESOLVED (2026-12-19, opt-in GNU extension)

- **Context**: on a mesh fixed in space with `convection_apply -yes`
  neither the GNU nor the Professional 02-08-2026 convects the
  integration-point state (stress, plastic strains, kappa, damage,
  hypoplastic / Cam clay history, Maxwell stresses): it stays frozen at
  the integration points while the material flows through the mesh
  (probes, Engram 2775). For a fluid this is harmless; for a solid with
  memory (Eulerian forming, steady rolling) it is wrong physics.
- **Proposal**: convect the integration-point state (for example by
  re-interpolating it upstream along the mesh velocity each step, or by
  convecting a recovered nodal field and interpolating it back). This
  would be a deliberate class A divergence (GNU better than the
  Professional) and needs a project-owner decision.
- **Severity**: LOW (no corpus model relies on Eulerian solid history).
  **Effort**: large.
- **Resolved (2026-12-19)**: record `convection_intpnt_apply -yes` (default
  `-no` = Professional; owner: "el opcional apagado por defecto, claramente
  sí"). Semi-Lagrangian step at the start of every time step
  (`map.cc` `convect_intpnt_state`): each point takes the state at
  x - v dt, interpolated over the points of the element that contains it
  and bridged, direction by direction, to the face neighbours (owner: "sí,
  híbrido dirección por dirección con bar, quad y hex"). The plain
  in-element interpolation stalled below 0.42 element per step, a nodal
  projection (B) diffused even at rest, an explicit upwind correction (C)
  is unstable above one point spacing per step (prototypes,
  odd/tasks/c73-convect-intpnt-state.md L6-L8). Exact at one element per
  step; diffusive with small steps. Tests
  `convection_intpnt_apply1` / `_step1` / `_rest1` / `_2d1` / `_hex1` /
  `_tria1`. Class C row CONVECTION-INTPNT-APPLY.
- **Triangles, tetrahedra and prisms (2026-12-19)**: owner "vamos con
  triángulos, tetraedros y prismas en C73". General path (any non-tensor
  element in the mesh): linear interpolation on a local Delaunay simplex of
  the points of the element and its neighbours; equals a global Delaunay
  interpolation of the centroids for one-point tria3 / tet4 and the tensor
  path within 1 % on quad4. Tests `_tria1` (now a run, no longer the
  error), `_tet1`, `_prism1`, `_mixed1`, `_tria_2d1`.
- **Side records (2026-12-19)**: owner "pues vamos". The undrained
  pressure, the damage effective stress and the hardsoil initial gammap
  move with the same weights (tests `_undrained1`, `_gammap1`,
  `_damage1`). Nothing of C73 remains open.

### C72. Convected (Eulerian) stress path (F4 T6f K21 WU1b, 2026-10-12; nodal output resolved F4 T6f C72, 2026-10-13) — CLOSED 2026-11-25 (Professional-side residuals class D)

- **Decision** (owner 2026-11-25, class B triage round 3: "clase D"): the
  remaining Professional-side residuals (Stokes `validation_1` gap with and
  without `convection_apply`, `cd_method` rigid rotation with sigxy dropping
  to 0 from t = 0.6) are Professional-suspect; the GNU keeps its behaviour.
  Convecting the integration-point state stays an optional GNU improvement.

- **Corrected premise (2026-10-13, Engram 2775)**: the Professional
  02-08-2026 does NOT convect the integration-point stress. A sigzz,
  sigxy or isotropic-pressure sin^2 pulse (node_dof +
  `global_element_dof_from_node_dof -yes`) stays bit-frozen at the
  integration points and at the nodes for t = 0..2 (elastic and fluid,
  Stokes `-yes`/`-no`, velocity prescribed or free, uniform or parabolic
  shear, `-updated` or `-updated_linear`). The earlier wording ("the
  Professional convects / sweeps the stress") was wrong.
- **Resolved (`c1a1ae9`)**: the GNU nodal stress output. With the stress
  dof convected (`stress_recovery_absolute` 0) the lumped mass of the
  incremental update used the per-element recovery weight F/volume
  (`miscel.cc` `sri_stress_recovery_weight()`, `general.cc` lumped
  block) while the convective term used h, so the nodal stress moved at
  about v*volume_ip (0.055 for volume_ip 0.0625 and 0.011 for 0.0125 at
  v = 1). Fix: the convected stress dof is recovered absolutely, as
  everywhere else (the Professional's node stress is the recovery of the
  integration-point stress); the convective terms are skipped for it.
  `test-2026/convected_stress_recovery1` (40 quad4, uniform v = 1,
  elastic, sigzz pulse): post_point 0.5 / 1.0 / 0.5 at x = 1.5 / 2.0 /
  2.5, t = 2 = Professional; before 0.348732 / 0.904484 / 0.6481. The
  velocities never depend on the nodal stress (A/B on every input with
  `convection_apply -yes`: velocities bit-identical, nodal stresses move
  up to 1.3 % of their maximum on `validation_1` / `stokes_*`). The
  incremental path remains only with an independent strain unknown
  (`materi_strain_total`, e.g. sfnet `strconv1`, unchanged byte for byte).
- **Remaining (Professional side; (1) class D, (2)-(3) class B)**: (1) `validation_1` drift
  of the Professional (-0.0391 / -0.0179 / +0.0034 at t = 1 / 2 / 3,
  dt-converged), independent of `global_element_dof_apply`,
  stabilization, predictor and density; the GNU is steady at -0.057,
  inside the GAMM range -0.066 .. -0.018 (DIVERGENCES C72-V1, owner
  decision 2026-10-13: Pro-suspect; class D since 2026-10-18, decided,
  no longer open; guard `test-2026/validation1_steady1`). (2)
  Stokes flow: the Professional `validation_1` without the stokes record
  0.1465713 vs GNU 0.144159 = Pro `convection_apply -no` 0.1441588, a
  convection-gated, density-independent residual
  (`test-2026/stokes_default1` tolerates it, 0.003). (3) Original
  test-2014 `cd_method` rigid rotation (`-ra 1 4 -ra` node list): Pro
  sigxy 10.78, 9.89, 6.99, 4.22, 1.25, then 0 from t = 0.6; GNU 0.744 /
  3.642 at t = 1, not converged in dt or mesh. Both codes accumulate the
  compressibility pressure at the integration points linearly in time
  (not convected). Mechanisms of (1)-(3) not identified.
- **Severity**: LOW. **Effort**: medium (diagnosing a Professional-side
  effect without its source).

### C80.1. Selective / B-bar integration or an adaptive reduced factor (owner 2026-10-16, F4 T6f C80) — RESOLVED 2026-10-16 (F4 T6f C80.1)

- **Resolution** (F4 T6f C80.1, 2026-10-16, `b47c39c`): owner decision 2026-10-16:
  extend the GNU-only `group_element_selective_reduced_integration` with
  `-volumetric` (B-bar: volumetric part κ m m^T at the 1-point centroid,
  deviatoric part full Gauss, B-bar stored stress) and `-both` (shear +
  volumetric); `-yes` unchanged; opt-in only. Analytic: Lamé ν 0.4999
  8x16 −0.19 % (Gauss −80 %, Pro f=10 −11 %), no pressure checkerboard,
  no hourglass. Soft on 1-element-thick bending meshes (exact element
  behaviour, documented). Not done (owner questions): plasticity (scope
  stays linear elastic), axisymmetry (refused), the λ/μ split variant
  (better coarse bending, measured), an adaptive reduced factor.
  Tests `test-2026/sri_*` (4). Docs: user/dev
  `group_element_selective_reduced_integration`.
- **C80.2 follow-up** (F4 T6f C80.2, 2026-10-16, `5993499`, still closed): owner
  decision 2026-10-16: the λ/μ split added as `-lambda` (Hughes 1977:
  only λ·m·mᵀ at the centroid point, the 2μ part full Gauss; isotropic
  linear elastic only, non-isotropic groups refused, plane stress
  dropped as for `-volumetric`), `-both` removed (input error; enum
  slot reused by LAMBDA, numbering unchanged). Gate (owner): measured
  on the C80.1 problems before shipping, passed: Lamé ν 0.4999 8x16
  −0.24 % (−0.19 % `-volumetric`), no element-level checkerboard
  (0.1 %), cantilever 10x1 ν=0.3 −4.9 % (`-volumetric` +22 %), no
  hourglass, rigid-only zero eigenvalues (quad4 3, hex8 6). Tests
  `test-2026/sri_lambda_*` (3), `sri_both_removed_error1`.

- **Context**: the C80 `-reduced` rule (= Professional) applies one
  factor to the whole stress. The analytic study of C80 (plane-strain
  cantilever, thick cylinder, point load; tip / inner-radius error vs
  exact): f = 1 is stiffer than Gauss in bending (20x2 -46 % vs -11 %)
  and locks volumetrically (nu 0.49, 8x16: -11 %); f = 10 (the manual
  default) overshoots bending (20x2 +31 %, 40x4 +6.3 %, one element
  thick 10x1 +2100 % hourglass, zig-zag under a point load, no solver
  warning) but removes the volumetric locking (nu 0.49 -0.13 %, nu
  0.4999 -11 % vs Gauss -80 %); f = 2 is best in bending (40x4 -0.7 %,
  20x2 -2.8 %) and still locks near nu 0.5 (0.4999: -75 %).
- **Candidate**: selective / B-bar integration (volumetric part at 1
  point, deviatoric part at f ~ 2 or Gauss), or an adaptive f(nu). An
  explicit per-group opt-in, NEVER the default. It is a GNU extension
  (class C): a new keyword or value, to be decided by the owner before
  the work starts. Relation with the existing
  `group_element_selective_reduced_integration` (shear-only SRI) to be
  decided too.
- **Verification**: the C80 analytic cases (scripts in the C80 work
  notes) plus patch tests; no Professional reference.
- **Severity**: LOW. **Effort**: medium.

### C80. `group_integration_method -reduced` refused by the GNU (F4 T6f C79, 2026-10-13) — RESOLVED 2026-10-16 (F4 T6f C80)

- **Resolution** (F4 T6f C80, 2026-10-16, `995de49`): implemented after
  135 Professional 02-08-2026 probes (residual <= 2e-13). quad4/hex8 2x2
  (x2): points at iso +-1/f, equal weights; `-minimal`: 1 point. bar2
  default 1 point, `-maximal` Lobatto; bar3/quad9/hex27 Lobatto -1,0,1
  (factor ignored), `-minimal` 2-point Gauss; tria3/tet4/prism6 ignore
  the method. Nodal recovery of the quad/hex rules: physical linear fit
  plus the arithmetic mean, also with the points at the nodes (unlike
  `-lobatto`). Axisymmetric: an element with a node on the axis is
  integrated with Gauss for any factor (Pro probe at f = 1 and f = 2).
  Default factor: the GNU applies the manual 10, the Professional 1
  (owner 2026-10-16: deliberate divergence class A, DIVERGENCES C80).
  Tests `test-2026/reduced_quad4_f2_1`, `reduced_quad4_f10_1`,
  `reduced_hex8_f2_1`, `reduced_quad9_minimal1`, `reduced_quad9_maximal1`,
  `reduced_quad4_axisym1` (Pro targets 4e-6), `reduced_default_factor1`
  (GNU default): RED rc 1, GREEN, every node_dof = Pro within 5e-12. Not
  done: bar3 `-reduced` recovery (Pro linear fit, GNU 1.3-2.3 % off; C67, resolved 2026-10-16);
  the Professional element-average fallback at very large factor (1e6),
  not investigated. Follow-up: C80.1 (selective / B-bar, opt-in).

- **Symptom**: the Professional manual (6.623) lists `-reduced` (a
  weighted combination of the Lobatto and the 1-point rule, with a
  factor record) and the Professional 02-08-2026 runs a quad4 group with
  it; the GNU stops with "I do not know : -reduced". The GNU user manual
  page `integration_quadrature_and_stress_recovery` listed `-reduced` as
  accepted (corrected 2026-10-13).
- **Fix candidate**: implement the reduced rule after measuring the
  Professional stiffness and recovery with it, or document it as not
  supported.
- **Severity**: LOW (no corpus input uses it). **Effort**: medium.

### C79. Nodal recovery of the Lobatto quad4 is volume weighted; the Professional takes the arithmetic mean (F4 T6f C71, 2026-10-13) — RESOLVED 2026-10-13 (F4 T6f C79)

- **Resolution** (F4 T6f C79, 2026-10-13): Professional 02-08-2026
  probes (prescribed nonlinear velocity at every node, distorted meshes
  of unequal element size, `element_intpnt_dof` -> `node_dof`, residual
  <= 5e-12 of a field scale 13-19): for the Lobatto rules with the points
  at the nodes (quad4 2x2, quad9 3x3, hex8 2x2x2, hex27 3x3x3; plane and
  axisymmetric off the axis) the per-element value is the point value at
  the node (the physical linear fit is 0.39-0.46 off) and the node is
  the arithmetic mean; for the quad9 2x2 / hex27 2x2x2 Lobatto
  `-minimal` (corner points) it is the physical linear fit `1,x,y(,z)`,
  as for the 2x2 Gauss rule (the point value is 0.18-0.19 off, also on
  a rectangle); quad4 / hex8 1 point already matched. GNU cause:
  `sri_stress_recovery_weight()` returned `h_inol` for every Lobatto rule
  (times the point volume in the lumped equation = volume weighting), and
  for the quad9/hex27 `-minimal` rules `h = 0` at the non-corner nodes, so
  the `materi.cc` stress block skipped them (sigxx 0 instead of up to
  16.5). Never measured before (`06e175d` kept `h` for the Lobatto rules);
  no earlier test or corpus target used `-lobatto` (sfnet `tube1` was
  NaN until C71). Fix (`miscel.cc` `recovery_fit_kind()` kind 3 point
  value, Lobatto point positions in `recovery_fit_shape()`; `polynom.cc`
  `pol()` sets `stress_recovery_gauss` for the `-minimal` Lobatto rules
  and a new `stress_recovery_lobatto`, both thread local). Tests
  `test-2026/recovery_lobatto_quad4_mean1`,
  `recovery_lobatto_quad4_axisym_mean1`, `recovery_lobatto_hex8_mean1`,
  `recovery_lobatto_quad9_minimal1`, `recovery_lobatto_hex27_minimal1`
  (Professional targets 4e-6; RED rc 1, GREEN). sfnet `tube1` (modern
  keywords): every node_dof = Professional within 6e-8 (before: the
  r=1.25 column, node (1.25,0) sigxx -494.42 vs -407.64). Interface
  elements are not involved (`interface.cc` assembles forces only). The
  C71 leftover (`calcul_force.cc` `msf_element_rule()` replica of the
  on-axis switch) was closed in the same unit: test
  `test-2026/msf_axisym_lobatto_axis1` (momx_sig 1/6 = the `-gauss` run;
  before 0.5). Still unmeasured Lobatto rules: bar2/bar3, quad16, hex64
  (C67; bars and quad16 resolved 2026-10-16, hex64 rejected by both codes). Found: `group_integration_method -reduced` refused by the GNU
  (C80).

- **Symptom**: with `group_integration_method -lobatto` the GNU nodal
  stress of a quad4 is the volume-weighted average of the adjacent
  elements' point values at the node (`sri_stress_recovery_weight()`
  returns `h` for the node-containing rules, and the lumped sigma-dof
  equation multiplies it by the point volume). The Professional
  02-08-2026 takes the arithmetic mean of the elements' values at the
  node, as for its Gauss rules. Two plane quad4 of widths 1 and 2 sharing
  an edge (quadratic prescribed velocity): shared node sigxx GNU 6.525
  (weights 1/3, 2/3), Professional 6.15 = mean(5.025, 7.275); the same
  for axisymmetric off-axis elements (7.9 vs 7.525). Equal sizes agree.
  quad9 Lobatto: equal in the probe (the element values at the shared
  nodes coincide), so not discriminated.
- **Visible in**: sfnet `tube1` (`-lobatto` + axisymmetric) after C71:
  velocities = Professional (7e-9), nodal stresses = Professional except
  the r=1.25 column, where a Gauss axis element (weight 1, C71) meets a
  Lobatto element (weight = point volume 2*PI*r*w*detJ ~ 15): node
  (1.25,0) sigxx -494.42 vs -407.64 = mean(-308.77, -506.52).
- **Fix candidate**: return `h/volume` (each element weight 1) for the
  quad4 Lobatto rule, after measuring hex8 / quad9 / bar Lobatto and the
  interface elements (which also integrate at the nodes).
- **Severity**: LOW (only explicit `-lobatto` groups with unequal
  element volumes at a node). **Effort**: cheap fix, medium measurement.

### C71. sfnet `tube1` (`-lobatto` + axisymmetric) gives NaN in the GNU (F4 T6f K21, 2026-10-12) — RESOLVED 2026-10-13 (F4 T6f C71)

- **Resolution** (F4 T6f C71, 2026-10-13): first NaN at `polynom.cc`
  `pol()`: the Lobatto points of an element touching the axis lie at
  r=0, so the hoop entry `new_b += h/radius` is infinite (or 0/0) and the
  point volume `2*PI*r*w*detj` is 0; `B^T sig dV` = inf*0 = NaN in the
  velx right-hand side (`node_rhside` velx -nan on a one-element probe),
  then NaN velocities. Professional 02-08-2026 probes (one on-axis and
  one off-axis quad4/quad9 in a `-lobatto` axisymmetric group,
  `element_intpnt_dof`): the element touching the axis gets the Gauss
  points and values (identical to a `-gauss` run), the off-axis element
  keeps the Lobatto points. Switch on the node radius, absolute: 9e-10
  Gauss, 1e-9 Lobatto (scale 1e-6 with r=1e-10: Gauss; scale 1000 with
  r=1e-7: Lobatto), i.e. `|r| < EPS_COORD` (1e-9). The Professional
  manual (6.621, 6.623) does not mention it. Fix: `pol()` rebuilds the
  rule with Gauss when an axisymmetric Lobatto point has `|r| <
  EPS_COORD` (also sets `stress_recovery_gauss`, so the on-axis recovery
  rule of K21 applies). Test `test-2026/axisym_lobatto_axis1` (RED rc 1
  on 58af21e: node 3 vely 1.1, node 1 stresses 0; GREEN = Professional
  1e-9). sfnet `tube1` (modern keywords, `-updated_linear`): velocities
  = Professional within 7e-9; the remaining nodal stress difference at
  the r=1.25 column is the Lobatto recovery weighting, C79. The
  `post_calcul -materi_stress -force` replica of the rule
  (`calcul_force.cc` `msf_element_rule()`) applies the switch since
  F4 T6f C79 (2026-10-13).

- **Corpus**: sfnet `tube1` (`group_integration_method -lobatto`,
  `group_axisymmetric -yes`, h-refined quad4, viscous fluid).
- **Symptom**: GNU `node_dof` velocities NaN ("the iterative solver did
  not converge"); the Professional 02-08-2026 runs it (node 3 vely
  999.98, sigxx -158.25). The Pro `tube1` (default Gauss rule) runs in
  both programs and is a K21 test (`recovery_tube1_axis1`).
- **Cause candidate**: the Lobatto points on the axis have radius 0, so
  their axisymmetric volume `2*PI*r*w*detJ` is 0 (and terms divided by r
  are singular); how the Professional treats on-axis Lobatto points is
  not measured.
- **Next step**: one-element on-axis Lobatto probe in both programs
  (element_intpnt_dof, volumes), then decide.
- **Severity**: LOW. **Effort**: cheap probe, medium fix.

### C70. 3x3 quad9 and 3D recovery tables fit in natural, the Professional in physical coordinates (F4 T6f K21, 2026-10-12) — RESOLVED 2026-10-13 (F4 T6f C70)

- **Resolution** (F4 T6f C70, 2026-10-13): Professional 02-08-2026 probes
  (distorted / curved elements, `element_intpnt_dof` +
  `element_intpnt_coord` -> `element_dof`): quad9 3x3, hex8 2x2x2,
  hex27 3x3x3 and 2x2x2, tet10 5-point and prism6 6-point = linear least
  squares `1,x,y(,z)` in PHYSICAL coordinates (residual <= 1e-12 of the
  scale); hex8 1 point = the point value; axisymmetric quad9 (3x3 and
  2x2) with a node at r=0 = `sum h sig / sum h` (the GNU 2x2 used the
  linear fit there); node = arithmetic mean (1e-13). `miscel.cc`
  `recovery_fit_kind()` / `recovery_fit_shape()` / `recovery_fit_build()`
  generalised to 3D; the static natural table (F4 T9) removed. Tests
  `test-2026/recovery_hex8_distorted1`, `recovery_hex8_point_mean1`,
  `recovery_hex27_distorted1`, `recovery_tet10_curved1`,
  `recovery_prism6_linear1`, `recovery_quad9_curved1`,
  `recovery_quad9_axis1` (RED rc 1 on 421a3f4, GREEN). Side effect:
  `force11` hex27 nodal stresses = Professional (C57 recovery part).
  Found: the prism6 integration points differ (C75). Unmeasured rules
  stay in C67 (prism15, Lobatto, ...).


- **Symptom**: K21 WU1 probes (prescribed quadratic velocity at every
  node, viscous fluid, Professional `element_dof` vs the operators
  applied to its `element_intpnt_dof`): the Professional per-element
  value of a CURVED/distorted quad9 with 3x3 points and of a DISTORTED
  hex8 with 2x2x2 points is the uniform linear least squares in
  PHYSICAL coordinates (residual 1e-12), not the natural-coordinate fit
  of the GNU table (`sri_recovery_factor()` types 1 and 2): the natural
  fit is off by ~1.0 of a field scale 8 (quad9) and 1.1-1.5 of a scale 10
  (hex8). Equal on parallelograms / parallelepipeds (affine invariance),
  which is why the earlier probes matched.
- **Not changed in K21 WU1** (scope: 2D 2x2 / 1-point quad rules). The
  hex27 and tet10 tables are probably the same case (unmeasured; C57 hex27
  `force11` up to 3.5 % may be this). The geometry-dependent builder
  `recovery_fit_build()` (`miscel.cc`) generalises to 9 points directly;
  3D needs the 4-term fit and the 3D shape functions.
- **Next step**: extend `recovery_fit_kind()` to quad9 9-point (one line +
  test), then a 3D builder for hex8/hex27 (+ tet10 probe), corpus A/B.
- **Severity**: LOW (nodal output only). **Effort**: cheap (quad9) /
  medium (3D). (Original entry, kept for history.)

### C69. Plane-stress membrane: the yy/zz split of the plastic strain is first order in dt (F4 T6f, 2026-10-12) — CLOSED 2026-12-12 (= Professional)

- **Closed (2026-12-12)**: Professional 02-08-2026 on the same model at dt 0.1 / 0.01 / 0.001: eppxx / eppyy / eppzz / sigxx / kap equal to the GNU to the printed digits (dt 0.1: eppyy -9.666210654698e-03, eppzz -6.414493912419e-03). The first-order split is the Professional behavior; a plane-stress-consistent return would diverge. Test `test-2026/membrane_epp_split1` (dt 0.1, tolerance 1e-9).

- **Deferred (2026-10-17)**: a plane-stress-consistent return plus a Professional eppyy/eppzz
  comparison (medium); GNU-only residual that converges with dt.

- **Context**: found while writing the guard tests of the deliberate
  divergences MEMBRANE-EPTZZ and MC-VERTEX-ZZ (owner decision 2026-10-12,
  class A in `DIVERGENCES-PROFESSIONAL.md`). Those two K15 items
  (`validation_3` eptzz, `mmc_tension` sigzz/eppzz) are closed as
  deliberate divergences with test-2026 `membrane_eptzz_total1/2` and
  `mmc_tension_vertex1/2`; this item is the GNU-only residual.
- **Symptom / evidence**: single quad4, von Mises 24.3 + kap hardening
  (slope 224), E 7000, nu 0.2, `group_materi_membrane -yes`, uniaxial
  stretch eptxx 0.02. Analytic (uniaxial Prandtl-Reuss): eppyy = eppzz =
  -0.0080414, eptzz -0.0088249. GNU eppyy / eppzz / eptzz:
  dt 0.1 -0.009654 / -0.006426 / -0.0072102;
  dt 0.01 -0.008236 / -0.007847 / -0.0086300;
  dt 0.001 -0.008061 / -0.008022 / -0.0088050. eppxx 0.01608, sigxx
  27.42, sigzz ~0 and tr(epp) = 0 at every dt; eptzz = -nu sigxx/E +
  eppzz holds (the stored total is consistent).
- **Root cause (probable)**: `membrane_apply()` (`membrane.cc`, called in
  `stress.cc` `set_stress()` ~1871) makes sigzz zero with an ELASTIC zz
  strain correction on the trial stress, before the plastic return; the
  return of a step therefore does not see an exact plane-stress state.
- **Fix candidate**: a plane-stress-consistent return (iterate the zz
  correction with the plastic return, or the reduced plane-stress return
  mapping). Needs a Professional comparison of eppyy/eppzz first.
- **Severity**: LOW (converges with dt; the total eptzz is stored).
  **Effort**: medium.

### C68. Other integration-point state variables read back from the nodes (F4 T6f WU2, 2026-10-11) — RESOLVED 2026-10-12

- **Symptom / evidence**: the ELEMENT_DOF masks of `elem.cc` `elem()`
  (read ~636-650, write ~812-825) restore/store only the history
  variables, stresses, the epe/epp/ept/epi strains, svloc/svnonloc and
  (since F4 T6f WU2) kappa. Every other state that the constitutive
  update reads from `old_unknowns` is therefore the h-lumped NODAL value
  interpolated back to the point, the defect fixed for kappa in WU2:
  `materi.cc` `old_kapsh` (`kapsh_indx`, ~287), `old_cap1pc`
  (`cap1_indx`, ~292), `old_rho` (`rho_indx`, ~265, kinematic
  hardening), `old_damage` (`dam_indx`, ~297) and the Maxwell stresses
  `old_msig` (`mstres_indx`, ~262). `old_f` and `old_substeps` are only
  used for their own nodal output (not state inputs).
- **Not changed**: no Professional evidence per variable yet (kappa was
  validated on `validation_3`). Candidate tests: Pro `other` models with
  `materi_plasti_kappa_shear` (MC hardening-softening), cap1, rho,
  damage, Maxwell.
- **Fix candidate**: the same two-line mask extension + the IP write in
  `materi.cc`, one variable at a time with a two-element probe vs the
  Professional and a corpus A/B.
- **Severity**: MEDIUM (wrong hardening history on non-uniform fields).
  **Effort**: cheap per variable, medium with the evidence.
- **Status**: **RESOLVED 2026-10-12 (F4 T6f, `70235c6`)**: the manual
  (4.10, 4.15, 4.17, 4.25, 4.27) treats the five as point history, like
  kappa (4.24), so it is a GNU defect fix. `elem.cc` masks (read and
  write) gain kapsh, cap1, dam, the rho range and the Maxwell range
  (feature-guarded); `materi.cc` the old h-weighted blocks are replaced
  by one block after the kappa block, outside the h guard, with
  `strain_recovery_weight()` and the IP write; `general.cc` denominator
  weight. Verified on four-tria3 probes against the Professional
  02-08-2026 (tests `test-2026/damage_ip_state1`, `rho_ip_state1`,
  `kappa_shear_ip_state1`, `maxwell_ip_state1`, all RED rc 1 on the
  previous binary, GREEN rc 0): damage reactions 1.9e-1 -> 5e-13
  (relative), rho 1.1e-1 -> 7e-6, kapsh 1.3e-2 -> 1.5e-4, Maxwell nodal
  msigyy 8.4e-2 -> 5e-4. cap1 is changed for consistency with the
  manual only (no Professional evidence, C68b). Corpus A/B on omen
  (`f4t6f_c68_runs`): no rc or class change, no node_dof change above
  1e-10. Residuals found: C68a, C68b, C68c, C68d.

### C68a. Professional Maxwell chain differs from the analytic solution (F4 T6f C68, 2026-10-12) — DECIDED 2026-10-18 (class D, Professional-suspect)

- **Decision (owner 2026-10-18)**: class D, GNU kept (DIVERGENCES C68a,
  SEGUIMIENTO Descarte). Analytic: dmsig/dt = E_c r - msig/tau, msig(0) =
  0, so msig(t) = E_c tau r (1 - exp(-t/tau)) = 7e3 x 0.3 x (-0.01) x
  (1 - exp(-1/0.3)) = -20.2508461397; GNU equals it to 12 digits at dt
  0.1 and 0.01. Professional 02-08-2026: -23.8131 (dt 0.1), -20.5902
  (dt 0.01), -20.2846 (dt 0.001), a first-order time-discretisation
  error; at dt 0.1 it exceeds the bound E_c tau |r| = 21. Guard test
  `test-2026/maxwell_relaxation_analytic1` (1e-6 relative; a wrong
  target gives rc 1). Probes: scratchpad `c68a/`.

- **Symptom / evidence**: homogeneous one-chain relaxation probe (tau
  0.3, constant strain rate): Professional 02-08-2026 msig -23.81; the
  analytic E*tau*rate*(1-exp(-t/tau)) and GNU -20.25. On a
  non-homogeneous field the Professional also gives msigxx != 0 where
  GNU gives ~0. The C68 test `maxwell_ip_state1` matches the
  Professional within 5e-4 nonetheless (the difference is the chain
  law, not the IP state).
- **Classification**: class D since 2026-10-18 (was class B,
  Professional-suspect, not decided).
- **Severity**: LOW. **Effort**: done (guard test + class D row).

### C68b. cap1 model: GNU and Professional differ at model level (F4 T6f C68, 2026-10-12) — DECIDED 2026-11-28 (class D, Professional-suspect; name and sign = Professional)

- **Decision (owner 2026-11-28)**: class D, GNU hardening kept
  (DIVERGENCES C68b, SEGUIMIENTO Descarte); the history follows the
  Professional name and sign. Measured (T13 round 3, hex8 isotropic
  compression, scratch probe `c68b/iso.dat`): (1) the old evidence came
  from a probe without `global_element_dof_from_node_dof -yes` (C100):
  the Professional ignored the initial value 100 and started from 0;
  (2) the Professional dof is `c1his`, stored <= 0, and the initial
  value is read sign-insensitive (+100 and -100 give identical
  results), while GNU had `pc` >= 0; (3) the Professional returns the
  stress to the cap of the start-of-step c1his and updates it
  afterwards (isotropic path sigma(n) = c1his(n-1)): sigxx -203.746 /
  -213.871 / -214.883 at dt 1 / 0.1 / 0.01, first order, towards the
  GNU value -214.996, which is dt-independent and equals the analytic
  100 + 1.38 K H/(K+H). Change: label `pc` -> `c1his` (database.cc),
  stored -pc with a sign-insensitive read (materi.cc, plasti.cc), nodal
  value set to -|c1his| after each step (dof.cc, was a clamp >= 0);
  the law (stress.cc) is unchanged. Guard tests
  `test-2026/cap1_c1his_analytic1` (initial 100) and
  `cap1_c1his_negative1` (initial -100), RED before (`I do not know :
  -c1his`). Inputs `test-2014/mcap1`, `mcap1_comb`, `mstrain_cap`:
  target `-c1his -110.4`. Differential vs the previous binary on the
  five cap inputs: only the label, the sign of the history column and
  `time_calculation` change (magnitudes within 2e-11).

- **Deferred (2026-10-17)**: model-level cap1 investigation (medium/expensive), no corpus
  case affected.

- **Symptom / evidence**: cap1 probe: Professional c1his -17 vs GNU pc
  108; reactions differ by a factor 6. The cap1 IP-state change of C68
  could therefore not be verified against the Professional.
- **Classification**: class B, cause unknown.
- **Severity**: LOW. **Effort**: medium/expensive (cap1 law and its
  history variable, `group_materi_plasti_cap1`).

### C68c. Mohr-Coulomb hardening-softening on kappa_shear: 1.2x off the Professional (F4 T6f C68, 2026-10-12) — RESOLVED 2026-11-28 (= Professional, owner decision 2026-11-28)

- **Resolved (2026-11-28, class B triage round 3)**: measured on one quad4 in vertical compression (E 7e3, nu 0.2, `-total_linear`, `0.5 10 0.1 0.3 2 0.05 0.01`, 10 steps of -0.01, `kapsh`). Two causes:
  1. At the default 2 global iterations neither program is converged (sigxx is not 0): GNU sigyy -3.445, Professional -5.832. This is most of the 1.2x and is a separate item, C151.
  2. With 40 iterations the GNU gave -5.42435 and the Professional -5.53282. The dilatancy angle psi(kapsh) of the flow direction used the step-start kapsh (`pl_unknowns` of the C35 follow-up). The Professional reads kapsh from the previous global iteration, which is the end-of-step value at convergence. A one-line experiment with `new_unknowns` gave -5.532798.
- **Fix** (owner: local fixed point, 2026-11-28): `stress.cc` computes every flow direction from `dir_unknowns` (step-start kappa/kapsh at first); when the return ends with other values, the whole return is redone with the end values, at most 50 times. The yield rules keep `pl_unknowns`, so the result stays independent of the number of evaluations. GNU -5.53280 / kapsh 9.95255e-3, Professional -5.53282 / 9.95254e-3. Test `mohr_coul_hs_flow_kapsh1`.
- **Also measured**: without `materi_plasti_kappa_shear` the Professional stops (`materi_plasti_kappa_shear should be initialised`); the GNU uses kappa (DIVERGENCES class C row MC-HS-KAPPA-FALLBACK).

- **History**: deferred 2026-10-17 (class B, F4 T6f LOW queue), cause unknown.

- **Deferred (2026-10-17)**: cause unknown, homogeneous model-level difference (medium).

- **Symptom / evidence**: homogeneous control `c68_kapsh2*` (scratch
  probes of the C68 investigation): GNU and the Professional differ by a
  factor 1.2 with `group_materi_plasti_mohr_coul_hardening_softening`
  driven by `-kapsh`; homogeneous, so not the IP-state defect (the von
  Mises kapsh test `kappa_shear_ip_state1` matches within 1.5e-4).
- **Classification**: class B, cause unknown.
- **Severity**: LOW. **Effort**: medium.

### C68d. `materi.cc` old-state read uses the Maxwell loop index (F4 T6f C68, 2026-10-12) — RESOLVED 2026-10-12 (`2327083`)

- **Symptom**: in the old-state read loop of `materi()` the Maxwell loop
  overwrites `indx` with `m*MDIM*MDIM + idim*MDIM + jdim`, and the
  following `old_rho[indx]`, `old_epi[indx]` and `old_epp[indx]` reads
  use it. With one chain the value equals the intended index; with two
  or more chains and rho, epi or epp initialised they write past the
  9-entry arrays. Found by code reading; untested combination, no
  Professional comparison involved.
- **Fix candidate**: recompute `indx = idim*MDIM + jdim` after the
  Maxwell loop (or use a separate index) plus a two-chain + plasticity
  test.
- **Severity**: LOW (latent; memory safety when triggered).
  **Effort**: cheap.
- **Resolution** (F4 T6f C68d, `2327083`): confirmed by code reading
  (only the old-state read loop had the pattern; the C68 write block
  and the rotation loops use explicit indices) and by a test. With two
  chains the rho/epi/epp reads went past their 9-entry slices into
  `new_rho`, `new_epi` and `inc_epp` (inside the single `dbl_array`
  allocation, so an ASan/UBSan build reports nothing) and the real
  slots stayed 0: rho and epp never accumulated. The Maxwell read now
  indexes `old_msig[m*MDIM*MDIM + indx]`. Test `test-2026/
  maxwell_two_chains_state1` (von Mises + kinematic hardening, two
  identical chains = one chain with the summed stiffness, exact in the
  Professional 02-08-2026 too): previous binary rc 1 (node 1 reaction
  -13.32 vs -19.17), fix rc 0 (1e-11). The remaining GNU-vs-Professional
  difference of that model (one chain: reaction 2.5e-3, rhoyy 7e-3,
  msigyy 9 % relative) is the Maxwell relaxation item C68a.

### C67. Nodal recovery of the unmeasured element rules (F4 T6f, 2026-10-11) — RESOLVED 2026-10-16 (F4 T6f C67 `d875874` and C67 remainder `dc4a59a`)

- **Symptom**: F4 T6f WU1 aligned the nodal recovery of tria3 (1 point,
  3-point nodal rule), tria6, tet4 (1 point) and bar2 (1 point) with the
  Professional arithmetic mean (two-element probes, exact). The other
  rules outside the Gauss table still return `h_inol` (volume-weighted
  across elements): tet4 `-maximal`, bar2 with 2 points, bar3/bar4, the
  quad/hex Lobatto rules (`group_integration_method -lobatto`), tria3/tet4
  axisymmetric variants were not probed separately. Since C70
  (2026-10-13) hex8 1 point, hex27 2x2x2 and prism6 are measured and
  aligned; still `h_inol`: prism15, quad16/hex64, the Lobatto rules,
  tet4 `-maximal`, bar2 2 points, bar3/bar4. Since C79 (2026-10-13) the
  quad4/quad9/hex8/hex27 Lobatto rules are measured and aligned; the bar
  and quad16/hex64 Lobatto rules remain. C80 (2026-10-16): the
  Professional recovers the bar3 `-reduced` rules (Lobatto 3 points or
  Gauss 2 points) with the linear fit; the GNU keeps the `-lobatto` /
  Gauss bar recovery (1.3-2.3 % off on the C80 probe).
- **Bars and quad16 resolved** (F4 T6f C67, 2026-10-16, `d875874`): 65
  Professional probes (bar2/bar3/bar4 in 1D, quad16; Gauss, `-lobatto`,
  `-reduced` f=2/4, default/`-minimal`/`-maximal`; distorted, unequal
  sizes, every node). Rule = the quad/hex one: Gauss, `-reduced` and
  Lobatto `-minimal` = per-element physical linear fit `1,x(,y)`
  (residual 5e-13; natural fit 1e-2); Lobatto `-maximal` = point value
  (the bar4/quad16 interior nodes are at the Lobatto positions in both
  codes); arithmetic mean (length-weighted 1e-2 off); quad16 on the axis
  = `sum h sig / sum h` after the C71 Gauss switch. GNU cause: `h`
  weights (volume-weighted mean; bar3 Lobatto `-minimal` mid nodes 0),
  not intended (unmeasured fallback); no existing test covered these
  rules. Fix in `miscel.cc` (dimension-generic fit, nodes at the Lobatto
  positions) and `polynom.cc` (every `-reduced` Lobatto rule fitted);
  every probe node = Professional within 4e-12; 10 tests
  `test-2026/recovery_bar*`, `recovery_quad16_*`. `hex64` is rejected by
  both codes; truss/beam elements have no recovered nodal stress.
- **Remainder resolved** (2026-10-16, `dc4a59a`): enumeration of every
  rule `pol()` produces against the recovery dispatch; on the `h`
  fallback were tet4 `-maximal`, prism15 (every value) and prism6
  `-minimal` (C76). 81 Professional probes (tria3, tria6, tria3
  axisymmetric off/on the axis, tria6 axisymmetric, tet4, tet10, prism6,
  prism15; default/`-gauss`/`-lobatto` x default/`-minimal`/`-maximal`):
  tet4 `-maximal` = the 5-point Keast rule (manual 6.623; GNU had 4 nodal
  points) and prism15 = physical linear fit (5e-13), arithmetic mean.
  The prism15 7-point triangle table of `pol()` had (b,b)/(d,d) instead
  of (a,a)/(c,c) (a point outside the triangle, monomial error 0.025):
  corrected, elastic displacements 3.7 % -> 3e-11 from the
  Professional. tria3/tet4 axisymmetric: `pol()` forces 1 point
  (= Professional for the default; the `-maximal` difference is C83);
  tet4 never axisymmetric (3D). Every probe node of a changed rule =
  Professional within 6e-12. Tests `test-2026/recovery_tet4_maximal1`,
  `recovery_prism15_fit1`, `prism15_elastic_shear1`. Found: C66
  re-scoped (tria6 rule), C82, C83.
- **Fix candidate**: one two-element probe per rule (different size and
  stiffness), compare the Professional `node_dof` with the mean and the
  volume-weighted mean of its `element_dof`; extend
  `sri_stress_recovery_weight()` only for the rules proven to be the mean.
- **Severity**: LOW. **Effort**: cheap.

### C88. Spring element: elongation and `-spring1` right-hand side (F4 T6f C86, 2026-10-19) — RESOLVED 2026-10-19 (owner: fix)

- **Fix (F4 T6f C88)**: `spring()` (`spring.cc`) takes the elongation as
  the relative displacement projected on the direction (the record, or
  the INITIAL first -> second node axis), with the signed tangent
  `k dt dir dir^T` and the `-spring1` right-hand side / matrix at the
  right indices with a positive stiffness. Professional 02-08-2026
  probes (2D, k 10): oblique spring2 2.828427124746 (1 and 10 steps),
  rotated spring2 0 for every memory value, spring1 -2 with node_rhside
  +2, two oblique springs on a free node = analytic; the C86 probes now
  match (spring1 interior 100 / 5.496711 / -20, 3D oblique spring
  22.384 and section 100 / 10 / -4 / -40 / -6.3836). Tests
  `spring2_oblique_projection1`, `spring2_rotation_initial_axis1`,
  `spring1_projection1`, `spring_oblique_free1`,
  `spring2_updated_rotation1`, `post_element_force_2d_spring1_interior1`,
  `post_element_force_3d_truss_spring1`.

- **Measured** (Professional 02-08-2026 vs GNU, C86 probes,
  `post_element_force` strip): spring2 along its direction and along
  the motion: equal (55.385). Oblique spring2 (3D, direction 1 0 0, node
  6 -> 20): Professional 22.384, GNU -44.437 after one step, 8.093 after
  100 steps; aligned 3D spring2 6 -> 10 with bending: Professional
  -3.975, GNU -0.172; spring1 (direction 0 1, interior node): Professional
  4.503, GNU 21.168 (one step) / 6.256 (100 steps); spring1 (direction
  1 0, x loads only): Professional 1.887, GNU 9.899, and the GNU section
  force 40.2 instead of ~98 (no equilibrium).
- **Cause (code reading, not yet fixed)**: `spring.cc` takes the
  elongation as the change of the node distance (`array_distance`, the
  full motion, unsigned for spring1) while the force and the tangent act
  along `group_spring_direction` (`k dir dir^T`): the residual is not
  the derivative of the tangent, one step leaves an unbalanced force
  and the result is step-dependent. The Professional behaves as the
  projection `dir . (u2 - u1)` (linear, step-independent). In the
  `-spring1` branch `element_rhside[indx]` is written before `indx` is
  set for the current dof (stale index).
- **Severity**: MEDIUM (wrong spring forces for any spring that moves
  off its direction). **Effort**: cheap/medium (projection, the
  `-updated` memory keeps the rotating axis; spring1 index), plus corpus
  A/B.

### C89. Mohr-Coulomb interface dilatancy with `group_interface_gap` (F4 T6f C87, 2026-10-21) — DECIDED 2026-11-28 (class D, GNU = analytic; owner decision 2026-11-28)

- **Decided (2026-11-28, class B triage round 3)**: analytic answer of the `iface_mc_dil` geometry: tau = 0 (c = phi = 0), the slip 5 is plastic and opens the interface by 5*tan(psi) = 2.887; the left block (E 1000) is in series with kn 1000, so sigma_n = (-0.1 - 2.887)*500 = -1493.376 for any step size. Both programs gave it with gap >= 10. Cause of the other values: the gap test `strain_eff > gap` (`interface.cc`) read the accumulated relative displacement, which contains the dilatant opening (+1.393 at convergence), so a compressed dilating interface read as open. Fix (owner: "si"): when the trial reads open by the gap and the law dilates, the return is done as closed and the interface stays closed if the strain after the return is <= gap. GNU -1493.376 in the 18 probes (gap 1e20 / 10 / 0.5 / 0.01 / 0 / -0.01, dt 1 / 0.5 / 0.1). The Professional (-2971.967 with gap 0 to 0.5, 0 with gap -0.01) is class D. Tests `interface_mc_dilatancy_gap1`, `interface_mc_dilatancy_gap2` (RED before the fix); `iface_mc_dil_1step` target -2.97197 -> -1.49338. The strain output semantics found on the way are C152.

- **History**:

- **Measured** (Professional 02-08-2026, `iface_mc_dil` geometry: two
  quad4 blocks and a thick quad4 interface, c = phi = 0, psi 30 deg,
  right block pushed 0.1 and slid 5 over time 1): interface normal
  stress -1493.376 with gap 1.e20 or 10 for any step size; -2971.967
  with gap 0, 0.01 or 0.5 for any step size; 0 with gap -0.01 (a
  compressed interface reported open). The GNU after C87: equal for gap
  1.e20 / 10 and for one step with gap 0, 0.01 or 0.5; with two or more
  steps it gives -1493.376 for every gap below 10, and -2971.967 for one
  step with gap -0.01.
- **Cause (hypothesis)**: the Professional compares the gap with a
  normal measure that includes the dilatant opening (positive), not the
  accumulated effective strain. Not identified.
- **Tests**: `iface_mc_dil_1step` (default gap, one step, -2.97197 =
  Professional) and `iface_mc_dil` (explicit gap 1.e20, -1.49338 =
  Professional) are both pinned to the Professional.
- **Severity**: LOW. **Effort**: medium (probes of the per-step state).
- **Deferred** (owner 2026-11-01, closing F4 T6f): narrow scope (dilatancy
  plus a finite gap below 10 plus several steps) and a Professional
  answer that looks defective (0 stress on a compressed interface with
  gap -0.01); no manual rule decides it. Revisit after F5.

### C99. vtk and tecplot file names differ from the Professional (F5 W2 V2, 2026-11-02) — RESOLVED 2026-11-02

- **Measured** (Professional 02-08-2026, `control_post1` quad4 geometry):
  `control_print_vtk -yes` writes `<name>.vtk` (`-separate_index`:
  `<name>_000.vtk`), `control_print_tecplot` and `print_tecplot_calculation`
  append to `<name>.plt`. The GNU writes `tn<index>.vtk` and `tecplot.plt`
  (`print_vtk_calculation` already writes `<base>.vtk`). DIVERGENCES `C99`
  (class B).
- **Severity**: LOW. **Effort**: small (file names in `print_vt.cc` /
  `print_te.cc`; scripts and tests that read `tn*.vtk` / `tecplot.plt` must
  follow).
- **Resolution** (owner 2026-11-02 "sigamos a Pro", separate formats "el de
  Pro"): measured Professional names implemented in `print_vt.cc` /
  `print_te.cc`, including `-separate_index` / `-separate_sequential` (the
  GNU ignored them) and the truncation of `<name>.plt` at the start of a
  run. Against the manual 6.339 names: DIVERGENCES `VTK-TECPLOT-NAMES`
  (class A). Six test-2026 tests; the test-2014 `vtk_*1` inputs use
  `-separate_index`.

### C100. `global_element_dof_from_node_dof` default (F5 T2 V5b, 2026-11-03) — RESOLVED 2026-11-03

- **Measured** (Professional 02-08-2026, probes f5/v5b `d_*`): the manual
  (6.554) and the Professional default is `-no`: `node_dof` stresses of the
  input are not taken into the integration points. The GNU default stays
  `-yes` (its behaviour before the record existed). DIVERGENCES
  ELEMENT-DOF-FROM-NODE-DOF-DEFAULT (class B).
- **Severity**: LOW. **Effort**: small (initial value in `top.cc`), but
  about 200 suite inputs hold `node_dof` records and may change.
- **Status**: **RESOLVED 2026-11-03** (owner decision: "como manual y
  Pro"). Default `-no`. The first flip broke `hypo_masin_history_slots1`
  (initial state from `control_reset_dof`, no `node_dof` input), which the
  Professional runs: `data.cc` now writes the reset dofs into the
  integration points under `-no`, with the reset value evaluated at the
  point coordinates (= Professional element_intpnt_dof of
  control_reset_value_exponent1 / _logarithmic_first1). 24 suite inputs
  that give their initial state in `node_dof` (dof1, hypo1-4, cda1,
  smooth1, mhardsoil_*, m*diprisco*, mc_pressure_min*, mcap1, mcap1_comb,
  mstrain_cap, groundflow_total_pressure_tension,
  hardsoil_kappa_iterations1/2, hypo_wolff_igs_oedometer1/2) and
  convected_stress_recovery1 write
  `global_element_dof_from_node_dof -yes`; they fail the Professional
  parser for other keywords, so their Professional default run could not
  be compared. Test `global_element_dof_from_node_dof3` pins the default.

### C101. `global_node_dof_empty -yes` and the displacement (F5 T2 V5b, 2026-11-03) — RESOLVED 2026-11-03

- **Measured** (probes `c_def`, `c2_def`): the Professional zeroes every dof
  of a node only connected to empty elements except the displacement; the
  manual (6.552) says every dof. The GNU follows the Professional for now.
  DIVERGENCES GLOBAL-NODE-DOF-EMPTY-DISPLACEMENT (class B).
- **Severity**: LOW. **Effort**: small (`bounda.cc` `node_dof_empty_apply()`).
- **Status**: **RESOLVED 2026-11-03** (owner decision: keep the
  displacement, as the Professional and the current GNU; zeroing it risks,
  with an updated memory, nodes of a re-activated element lying inside
  other elements). No code change; DIVERGENCES row moved to class A.

### C102. Velocity of a node without stiffness (F5 T2 V5b, 2026-11-03) — RESOLVED 2026-11-27

- **Measured** (probes `c_no`, `c2_no`): the Professional gives a node that
  is only connected to empty elements zero velocity even with
  `global_node_dof_empty -no`; the GNU leaves it unchanged (node_lhside 0),
  so the displacement grows by v*dt. Pre-existing. DIVERGENCES
  NODE-NO-STIFFNESS-VELOCITY (class B).
- **Severity**: LOW. **Effort**: small/medium (solver rows with a zero diagonal).
- **Resolved 2026-11-27 (class B triage round 3, owner: "vamos con ello")**:
  Professional 02-08-2026 probes nnsv p1-p3, p8, p9 (`group_type -empty`
  and a dead `group_time` group, 1 and 3 steps, one prescribed velocity
  component): with `-no` each velocity component without `bounda_dof` is 0
  and its displacement keeps the start value; prescribed components are
  driven; every other dof (strains, stresses, kappa, work, temperature) is
  kept. `bounda.cc` `node_dof_empty_apply()` applies it at the step end;
  all node dofs = Professional (4e-11). Tests `global_node_dof_empty2`
  (expected values corrected), `global_node_dof_empty_no_velocity1/2`.

### C103. `dof_element_dof` set (F5 T2 V5b, 2026-11-03) — CLOSED 2026-12-06 (class D VOID-START-LOST)

- **Measured** (probes `g_w`, `g_f`, `g_vf`): the Professional marks every
  non-principal dof except the displacement `-yes` (work, f, void too); the
  GNU remembers only the constitutive states per element and marks those.
  DIVERGENCES DOF-ELEMENT-DOF-SET (class B). **Closed 2026-12-06**: the
  re-measure (probe des2) shows `gvelx`, `gvely`, `saturation` `-no` in the
  Professional too; only `void` differs, and the Professional loses the
  start void (class D VOID-START-LOST, owner "si, clase D"); test
  `gurson_void_start1`.
- **Severity**: LOW. **Effort**: medium (per-element storage of the extra
  dofs in `elem.cc`, with a check of every reader).
- **Partly resolved** (2026-11-25, odd/tasks/user-manual.md T12): the
  measurement (probes des w1-w3) showed that GNU f and work differed from
  the Professional at the integration points and at the nodes: `materi.cc`
  never wrote them in the integration point, so the slots held the node
  values of the previous iteration interpolated back (smoothed twice, one
  iteration behind) and the next step started from them. Now they are
  integration-point states recovered like kappa/damage (`strain_recovery_weight`)
  and marked `-yes`: integration-point and node values equal the
  Professional (also with plastic yielding). Open: `materi_void_fraction`
  and the other non-principal dofs. Found on the way, not changed: the
  `elem.cc` restore/store windows of the strain blocks are 9 slots wide
  (MDIM*MDIM) for 6 slots, so the `epp_indx` window also covers the next
  dofs (f, work, or the first stress slot).
- **Nonlocal models** (independent verifier, 2026-11-25): the nodal f is the
  input of the nonlocal `fn` (`nonloc.cc`) and of the gradient term
  (`plasti.cc`), so the stresses of `materi_plasti_f_nonlocal` models change
  (examp19: post_point 1 sigxx 0.112096 -> 0.115507, kap 0.00654020 ->
  0.00655852; up to 0.34 % in sigxx; f uniform under a uniform stress
  now). Owner 2026-11-25: "opción 1, acepta el cambio y documéntalo". Test
  `test-2026/materi_plasti_f_nonlocal_recovery1`. The Professional rejects
  `options_nonlocal` (no reference).

### C104. `dof_limit` and prescribed values outside the limit (F5 T2 V5b, 2026-11-03) — DECIDED 2026-11-25 (class A, owner)

- **Decision** (owner 2026-11-25: "si, a mi también me parece más correcto lo
  que hace GNU. Si el dof prescrito está fuera de límites, archivar ese valor
  no es físico"): the GNU keeps clamping the prescribed node before the
  material pass. DIVERGENCES DOF-LIMIT-PRESCRIBED (class A).

- **Measured** (probe `b_m22`): the Professional element pass uses the
  unclamped prescribed values; the GNU post-solve material pass sees the
  clamped ones. Final `node_dof` equal. DIVERGENCES DOF-LIMIT-PRESCRIBED
  (class B).
- **Severity**: LOW (contradictory input). **Effort**: small.

### C105. Temperature slot of `element_intpnt_dof` (F5 T2 V5b, 2026-11-03) — RESOLVED 2026-11-27

- **Measured** (probe `b_m22`, also on c01bb20): with `condif_temperature`
  and mechanics the GNU writes 0 in the temperature slot of
  `element_intpnt_dof`; the Professional writes the interpolated
  temperature. Output only. DIVERGENCES ELEMENT-INTPNT-DOF-TEMPERATURE
  (class B).
- **Severity**: LOW. **Effort**: small/medium (find where the condif
  element path skips the integration-point PUT).
- **Resolved 2026-11-27 (class B triage round 3, owner: "venga")**:
  Professional 02-08-2026 probes eidt t1-t5: the record holds the
  interpolated principal dofs (velocity, temperature, pressure), 0 in the
  displacement slots, and the point states. The GNU copy lists of `elem.cc`
  tested `i>=epe_indx && i<epe_indx+9` with the unused index -1, so they took
  the slots 0..7 (velocity, displacement); the temperature and pressure were
  never written. Fix: guards `index>=0` in the write and restore lists, the
  principal dofs written. This also closes the displacement slots of
  DIVERGENCES ELEMENT-DOF-DISPLACEMENT (`element_dof` = Professional). Tests
  `element_intpnt_dof_temperature1/2`, `element_intpnt_dof_pressure1`.

### C106. `control_reset_value_dof` combined with a spatial value record (C100 review, 2026-11-03) — RESOLVED 2026-12-08

- **Resolution**: own buffer `reset_value_spatial` for the spatial records;
  Professional probe temp 1 / 3 / 5 (GNU before 1 / 2.111 / 4.222). Test
  `control_reset_value_dof_spatial1`.

- **Found** (code reading, `data.cc` `reset_value_at()`): the dof diagram
  and the spatial coefficients share the buffer `reset_value_diagram`; the
  spatial `db()` read of the first point overwrites the diagram, so the
  following points read the spatial coefficients as the dof diagram.
  Pre-existing (the node loop before C100 had the same order). No suite
  input combines both records; not compared with the Professional.
- **Severity**: LOW. **Effort**: small (separate buffer per record).

### VG-SUCTION-DOF. Head dof read as a pressure in two terms (2026-11-25) — vertical stress RESOLVED, crack term CLASS D 2026-12-05

- **Found** (2026-11-25): after K09 the `pres` dof is the hydraulic head, but `group_groundflow_permeability_vertical_stress` (`sig - pres`) and the crack term of `group_interface_groundflow_total_pressure_tension` still read it as a pressure. The van Genuchten part was closed on 2026-12-03.
- **Resolution, vertical stress (2026-12-05)**: pairs of materi + groundflow elements in series (scratch `vsd`, k from the head drops) give the Professional rule: per integration point, `sigv` = last-axis normal component (`sigyy` 2D, `sigzz` 3D) of the point's own materi stress (the effective stress), absolute value, independent of the head, the elevation, the gravity direction and the `group_type` order; zero stress (no `-materi`) keeps `group_groundflow_permeability`. The GNU averaged the nodal stresses along the gravity axis minus the head. `materi()` now passes the point stress through a thread-local slot and `elem()` assembles `-materi` before `-groundflow`. Tests `groundflow_permeability_vertical_stress1`-`3` (= Professional 1e-10, RED on the base); differential on 30 materi + groundflow inputs: only `time_calculation`.
- **Resolution, crack term (2026-12-05, class D VG-SUCTION-DOF-CRACK)**: the Professional ignores `group_interface_groundflow_total_pressure_tension` (identical database on an opened interface, `water_height` 20 / +-1000, threshold -1, plastic tension; scratch `itp`). The old GNU term was dead too: its opening check read the scalar `strain_eff`, never assigned, and it only added a flow source `static - head` to the pressure rhs. Owner ("clase D"; "si solo documentamos D pero no divergemos ... no es D"; "si"): the GNU implements the manual 6.635 crack pressure: per opened pair the faces carry the larger (in absolute value) of the static `g*rho*(water_height - z)` (<= 0) and the pore pressure, added to the normal stress in the assembly (`interface.cc`). Test `interface_groundflow_total_pressure_tension1` (analytic, RED on the base); differential on the 42 interface inputs: identical.
- **Side finding (opened as class B GF-PORE-PRESSURE-GROUPS 2026-12-05)**: the continuum adds the pore pressure to its total stress (also in `-materi`-only groups when `groundflow_pressure` is on) while a closed interface carries no pore pressure, so the block face is pushed against the interface (in the crack test a closed column gets -1.5/(E+kn)). In the `itp` probe (head -10) the GNU interface closes (normal strain -0.0035) while the Professional opens it (+0.0075); without groundflow both give 0.0074990. Not measured further.
- **Severity**: LOW.

### GF-PORE-PRESSURE-GROUPS. Pore pressure on the skeleton in groups without -groundflow and on interfaces (VG-SUCTION-DOF side finding, 2026-12-05) — RESOLVED 2026-12-05 = Professional

- **Found** closing VG-SUCTION-DOF-CRACK: with the `itp` probe (head -10) the GNU interface closes (normal strain -0.0035) while the Professional opens it (+0.0075).
- **Investigation (2026-12-05, scratch `ipc`, gen.py / gen2.py)**: column of an explicit quad4 interface (side 1 fixed) + elastic block E 1000 (top fixed or pushed -0.01), kn 1000, heads prescribed, gravity -1, rho 1, no `group_interface_groundflow_total_pressure_tension`. Professional 02-08-2026 rule, exact in every probe:
  1. The continuum adds the total pore pressure `h - rho*g*z` to its total stress only in groups whose `group_type` holds `-groundflow` (manual 3193: "only ... for isoparametric finite elements which have groundflow data specified"). Block `-materi` only: no pore pressure (probe c: 0; GNU -0.00075 = -1.5/(E+kn), it adds it in every group when `groundflow_pressure` is on, `materi.cc` `if ( groundflow_pressure )`).
  2. An interface group with `-groundflow` loads its faces with the pore pressure, open or closed: P = mean of the pair's nodal total pressures (sides -4 / -2 -> -3, probes s1, s2; elevation z0 1, h -3 -> -2, s3; gravity 0, s7). Closed under compression: kn*u + P = block stress (s4: u3 -0.004 = (-10+2)/2000; recorded `element_interface_intpnt_stress` -4 = kn*u, the contact stress; block sigyy -6). Without `-groundflow` in the interface group: no pressure (s5, d). The GNU interface never carries the pore pressure (only the crack record since ab1ed98).
  3. A `-groundflow` group without any `group_groundflow_*` data stops the Professional (`Error, no GROUP_GROUNDFLOW_* data detected for group: 0`, s6); the GNU runs.
- **Scope**: validation suite inputs with `groundflow_pressure` and a `-materi` group without `-groundflow`: 2 (`alias_names_2026_4`, `interface_groundflow_total_pressure_tension1`).
- **Severity**: MEDIUM (wrong total stress next to non-groundflow groups and interfaces).
- **Resolution (2026-12-05, owner "si, convergemos al Pro")**: `group_type_has()` / `group_type_has_groundflow()` (groundfl.cc); materi.cc adds the pore pressure only in `-groundflow` groups; interface.cc loads the faces of a `-materi -groundflow` interface group with the pair mean total pressure, open or closed (the crack record replaces it on an opened pair). A groundflow-only interface (no `-materi`) gets no load: the Professional gives strain 0 on `groundflow_interface_velocity2`. Tests: `groundflow_pore_pressure_groups1` (6 columns = Professional), `groundflow_phreatic_only1` (top disy now = Professional -5.464051542641e-03, new target), `interface_groundflow_total_pressure_tension1` re-derived (0.005 / 0.002 / 0.002); all three fail on the previous binary. Differential on the 99 groundflow / interface inputs: only these three. Item 3 left as class C GF-GROUP-NO-DATA.

### VG-GSAT-MIXED-GROUPS. Transient nodal saturation at nodes of non-van-Genuchten groups (VG-KREL, 2026-12-05) — CLASS D 2026-12-05

- **Found** building the VG-KREL floor test: a pair of quad4 in series (group 1 saturated, group 2 van Genuchten `0.1 1 0.1 1 2`, pore pressure 50, initial `groundflow_saturation` 1, dt 1e3). Nodal saturation after 1 / 3 / 10 steps: node only in the saturated element GNU 1 / 1 / 1, Professional 0.759 / 0.393 / 0.2773; shared node GNU 0.638 / 0.367 / 0.2772 (factor 0.5 per step), Professional 0.457 / 0.319 / 0.2768; node only in the van Genuchten element 0.27650 in both from the first step. Heads identical. In the GNU only van Genuchten elements contribute to the lumped recovery (`groundfl.cc`); the Professional also relaxes the nodes of the saturated element and couples the nodes. Probes: scratch `vgk/mx1`, `mx3`, `mx10` (gen.py with 1 / 3 / 10 steps).
- **Severity**: LOW (transient output of the nodal saturation; the flow uses the point values). **Effort**: unknown (measure the Professional recovery rule: per-node relaxation, group 1 contribution, coupling).
- **Resolution (2026-12-05, class D)**: unit-vector probes (scratch `vgs`, `gen2.py`: one iteration, one node perturbed at a time) give the full one-iteration matrix of the Professional: the lumped projection `node = sum(w N s_ip) / sum(w N)` applied twice, with `s_ip` the van Genuchten formula in van Genuchten elements and the interpolation of the current nodal values in every other groundflow element (1D factor [[2/3, 1/3], [1/6, 1/3]] squared, y factor [[5/9, 4/9], [4/9, 5/9]]). Per step it applies the projection iterations + 1 times (2 / 3 / 4 / 6 iterations -> P^3 / P^4 / P^5 / P^7; 3 steps of 2 iterations -> P^9). It also smooths without any van Genuchten element and with `groundflow_nonsaturated_apply -no`. Owner 2026-12-05 ("clase D, claramente"): not followed, a smoothing by iteration count; the GNU rule is pinned by `groundflow_vangenuchten_mixed_groups1`.

### VG-KREL. van Genuchten relative permeability under suction differs from the Professional (VG-SUCTION-DOF, 2026-12-03) — CLASS D 2026-12-05

- **Found** closing VG-SUCTION-DOF: with the saturation equal to the Professional 02-08-2026 (total pore pressure at the integration point, saturated for p <= 0, lumped nodal recovery), a steady column with a real suction still differs. 2 quad4, head 0 at the bottom and 10 at the top, rho 1, g -1, `0.1 1 0.1 1 2`: node 3 pres 1.9117 in the GNU and 0.85224 in the Professional. The Professional is converged (20 iterations give the same) and its printed saturation follows its own head exactly. In a 10-element column, the flux balance gives a top-to-bottom k ratio of 2.9e-4 in the Professional against 9.5e-3 from the manual Mualem formula. A Python model of the manual formula reproduces the GNU exactly; k^2, the element centre, the nodal saturation, Se and S do not reproduce the Professional.
- **Severity**: MEDIUM (it changes non-saturated flow results). **Effort**: unknown (measure k(p) with one-element probes first). Owner 2026-12-03: "investigamos luego la permeabilidad relativa".
- **Resolution (2026-12-05, class D)**: pairs of elements in series (saturated + van Genuchten, head jump 2e-4) give the Professional krel as the head-drop ratio: krel = exp(-c(gl,gn) * ga * phi_p), exact over ga*phi 0.05..2, local, independent of dt, the element size, Sresidu and Ssat; c is irregular (gl 0: 4.76 / 4.46 / 5.11 / 0.62 / 0.09 for gn 1.5 / 2 / 3 / 4 / 5) and almost no reduction for gn >= 4. Both manuals state the Mualem formula, which the GNU follows. Owner 2026-12-05 ("si, perfecto"): class D, keep Mualem, converge the default floor of `group_groundflow_nonsaturated_eps_permeability` to the Professional 1e-4 (was 0). Test `groundflow_vangenuchten_krel_floor1`.

### C156. Professional step counters absent in the GNU (C58, 2026-11-30) — RESOLVED 2026-12-03

- **Found** closing C58: the Professional 02-08-2026 writes `number_steps` and `number_timesteps_total` (all steps, 15 after 10 + 5), `number_timesteps` (steps of the last `control_timestep` index, 5) and `number_iterations` (last step) to the database; the GNU writes none of them. Output only (targets or prints that name them fail in the GNU).
- **Severity**: LOW. **Effort**: small (four records in `database.cc`, counted in `top.cc`).
- **Resolution (2026-12-03)**: `number_steps`, `number_timesteps`, `number_timesteps_total` added and `number_iterations` made external; reset of `number_timesteps` when a control index is entered (also without a time step), increment before the prints of every time step. = Professional 02-08-2026 on separate-sequential prints across three indices, iterations 4 / 1 / default, a restart (15 / 5 / 15) and a run without time steps. Tests `number_steps_counters1`, `number_steps_counters2`. Page `manual-user/number_steps.md`.

### C155. Axisymmetric edge loads lumped at the node radius (C46c, 2026-11-29) — RESOLVED 2026-12-08

- **Resolution** (verifier correction the same day: tria3 / tria6 sides keep
  the node radius, as the Professional; test `axisym_edge_load_tria3_1`):
  consistent ring integral (`axisym_side_radius()`, area.cc);
  the Professional 02-08-2026 gives the uniform field (probes quad4 / quad9),
  now equal. Test `axisym_edge_load_consistent1`; `mesh_rotate_force_prism1`
  3D targets updated.

- **Found** comparing the 2D axisymmetric run with its 3D sweep (C46c): `area.cc` lumps an axisymmetric edge load as `ar * w_i * 2 pi r_i` (the node radius) instead of the consistent integral( N_i 2 pi r dA ). The total load is right, the distribution is first order: a uniform pressure on the top of a cylinder (2x2 quad4, r <= 1) gives the axis node no load and an axial displacement -0.00074 on the axis against -0.002 analytic (3D sweep -0.00206, uniform field); an axial ring load 0.5 <= r <= 1 differs from the 3D sweep by 28 / 12 / 6 % with 2 / 4 / 8 elements and both converge together. Not compared with the Professional yet (probably the same rule).
- **Severity**: LOW. **Effort**: small (the consistent radial weight per side node; measure the Professional first).

### C154. Edge loads on curved `-quad9` sides with a moving mesh (C39-UPD2, 2026-11-28) — CLOSED 2026-11-29

- **Found** closing C39-UPD2: `follow_material_end_moment1` (model of the Professional test `update2`, p-refined to `-quad9`) gives veliy(191) 12.2838 in the GNU and 12.2428 in the Professional 02-08-2026 (target 12.24 +- 0.1 met by both). The same model without p-refinement (`-quad4`) agrees to 1e-8 per step and 1e-6 after 100 steps once the mesh-motion timing (F3-INSTEP) is accounted for. Suspected cause: the GNU takes the load direction of a side from the chord of its end nodes (`area.cc`), which differs from the local normal of a curved `-quad9` side. Not measured.
- **Severity**: LOW. **Effort**: small (measure the Professional on a curved side, then the normal per side node).
- **Resolution (2026-11-29, with C135)**: the quadratic sides are now integrated consistently on the curved geometry (`area.cc` `quadratic_side_integrals`). `follow_material_end_moment1` gives veliy(191) 12.2290 (Professional 12.2428). A step sweep shows the remaining gap is first order in the step and both programs tend to the same limit (dt 0.01 / 0.005: Professional 12.2428 / 12.1406, GNU 12.2290 / 12.1337, extrapolated about 12.04), so the residual is the class A row FOLLOW-MATERIAL-ITERATION; the GNU error is the smaller one.

### C153. A prescribed node that is also an mpc slave (C41, 2026-11-28) — RESOLVED 2026-12-03

- **Found** in the C41 differential: `mpc_element_group_closest3` prescribes `-velx -vely` of nodes 8, 9 and 10, and `mpc_element_group` also makes them slaves (node 10 of node 4). The Professional 02-08-2026 keeps the prescribed value (node 10 vely 0); the GNU applies the tie and node 10 vely is -0.031 / -0.046 / -0.060 with 2 / 3 / 20 iterations (no convergence). Pre-existing; the test checks only the mpc records.
- **Severity**: LOW. **Effort**: small (skip the tie of a prescribed slave dof, or let the prescribed value win, as the Professional).
- **Resolution (2026-12-03)**: the Professional 02-08-2026 makes the tie INERT for every mpc class when a direct bounda record prescribes the slave dof: `other/mpc8` (user record, slave node 1 velx prescribed 0: Pro node 1 0, node 2 0.5, force 0.5 = its target; the GNU gave 0.875 / 0.875 / 0.125) and `closest3` (nodes 8 9 10 stay 0). Before, only the `-veln` generated ties were inert. `mpc_node_apply()` now applies that rule to every tie; the bounded flags set by value-constrained ties are cleared at the start of each pass (`mpc_value_applied`) so that the post-solve re-sync does not read them as direct prescriptions. Tests `mpc_slave_prescribed1`, `mpc_element_group_prescribed_slave1`. DIVERGENCES row removed.

### RESET-INTERFACE-TIMING. `control_reset_interface` applied at the step close in the GNU, at the step start in the Professional (C152, 2026-12-03)

- **Found** closing C152: compression + shear of a bar2 interface between two quad4 blocks [kn = kt = 1000], `control_reset_interface` at index 5. GNU sigma_n -0.2 at the reset index and -0.2333 three steps later; Professional 02-08-2026 -0.1444 and -0.2444. The GNU resets at the step close (`data.cc`, chosen 2026-09-15 for `creset_iface`); the Professional resets before the step, so the blocks spring back inside the reset step. `control_reset_interface_strain` keeps the stresses and gives the same values in both.
- **Severity**: LOW. **Effort**: small (move the full reset to the step start; check `creset_iface`).
- **Resolution (2026-12-06, = Professional)**: owner: "si, RESET-INTERFACE-TIMING". Manual 6.354 / 6.355 do not fix the moment. New probes (scratch rit): the Professional resets ONCE, before the first step of the control index, for both records (an index with 3 steps: full reset -0.2444 one step later, strain reset strain output -1.333e-4 over four steps); the GNU reset at the close of EVERY step of the index (-0.1296, -6.667e-5). `top.cc` `step_start()` now calls `control_reset_interface()` after `data()` when `first_of_control`; `data.cc` zeroes the strain history and the accumulated strain output records (full reset also the forces). Tests `interface_reset_timing1`-`3` (= Professional, RED on the base); the Professional tests `interface7` (strain -1) and `interface10` (strain 0, its own target, failed before) now equal the Professional; `creset_iface` target = the step increment 5.000749828e-4 (only internal record that changes).

### C152. Interface strain output records: last step in the GNU, accumulated in the Professional (C89, 2026-11-28) — RESOLVED 2026-12-03

- **Found** during C89: `element_interface_intpnt_strain` and `element_interface_strain_average` hold the relative displacement of the last step in the GNU (`interface.cc` `rec_strain` from `du_ip`, shear / 2; the old comment cites interface7). The Professional 02-08-2026 prints the accumulated values (`iface_mc_dil`, 10 steps: GNU 0.139338 0.25, Professional 1.393376 2.5). The accumulated GNU state is in `element_interface_strain_normal` (without the dilatant opening) and in the stress records.
- **Owner request (2026-11-28)**: "Conviene explicitar cómo imprimimos element_interface_intpnt_strain, independientemente de si convergemos o no". Documented in the user page `group_interface`, section "Output: interface strain records". Alignment not decided.
- **Severity**: LOW. **Effort**: small (accumulate the output; check interface7 and the targets that read the record).
- **Resolution (2026-12-03)**: owner: "vamos con eso, perfecto" to the accumulated records as the Professional plus a GNU-only record of the step value. `element_interface_intpnt_strain` / `element_interface_strain_average` = step-start value + step increment (written to `VERSION_NEW` only); new `element_interface_intpnt_strain_increment`; both resets restart the records from the start of the reset step. = Professional on compression + shear (9 steps: -3e-4 / 5e-4), strain reset (-3.333e-5 at the reset index, -1.333e-4 three steps later), `iface_mc_dil` (1.393376 / 2.5) and `control_restart_interface_history1` (-1.5e-3 / 7.5e-4). Tests `interface_strain_accumulated1`, `interface_strain_reset1`. The full-reset stress timing is the new row RESET-INTERFACE-TIMING.

### C151. Global convergence slower than the Professional with Mohr-Coulomb hardening-softening (C68c, 2026-11-28) — RESOLVED 2026-12-06

- **Found** during C68c: the quad4 compression of `mohr_coul_hs_flow_kapsh1` with the default 2 global iterations per step gives sigyy -3.62 in the GNU (after C68c; -3.445 before) and -5.832 in the Professional 02-08-2026; both converge to -5.533 with 40 iterations. Neither is converged at 2 iterations (sigxx is not 0), but the Professional is much closer. Cause not investigated (material tangent or iteration scheme).
- **Severity**: LOW. **Effort**: medium.
- **Resolution (2026-12-06, owner "por mi seguir al Pro, pero me preocupa lo que podemos romper por el camino"):** the material matrix is linear in both programs (Professional manual 6.377); the difference is the return. With the strain prescribed the Professional stress still changes with the global iteration count (1 / 2 / 3 / 40: sigxx -0.88472 / -0.90160 / -0.90411 / -0.90454): its yield (c, phi) and flow (psi) rules read kapsh of the previous global iteration, frozen in the return. The GNU used the step-start value plus the return's increment (C35 follow-up) and the C68c local fixed point. `elem.cc` passes the integration-point kappa / kapsh of the previous iteration (`ELEMENT_INTPNT_DOF` VERSION_NEW; the nodal interpolation moved `kappa_shear_ip_state1` away from the Professional) and `stress.cc` feeds them to every rule (`hist_unknowns`); the hardening-soil gamma_p is excepted (the Professional hardsoil relaxation does not depend on the iteration count; a lagged gamma_p oscillated). Probes = Professional to 1e-10 at 1 / 2 / 3 / 5 / 40 iterations. Tests `mohr_coul_hs_global_iterations1/2` (RED rc 1 on the base). A/B on the 59 inputs with `materi_plasti_kappa(_shear)`: 28 change; with a Professional run (converted where needed) 9 closer (mohr_coul_hs_flow_kapsh1 1.05 -> 3e-5, mmchs_soft 1.0 -> 3e-5, membrane_eptzz_total1/2 1.0 -> 1e-4, kappa_shear_ip_state1 4e-2 -> 5e-3, tensile_instability 1.0 -> 0.48, ...), the rest similar, none further; the hardsoil family unchanged. One GNU-pinned target moved: `materi_plasti_f_nonlocal_recovery1` (options_nonlocal, no Professional reference). New C157.

### C159. `geometry_moving1` result depends on the thread count (solver interface A/B, 2026-12-07) — CLOSED 2026-12-09

- **Closed (2026-12-09):** no thread dependence. On omen the final sigyy is -0.353964753914 with 1, 2, 4, 8 and 16 threads (current binary, and the solver-base and F6 pre-pool binaries at 1 and 4 threads). Bisection: the parent of `cc9a1c1` (C145, slow deletion) gives -0.348912581336, `cc9a1c1` gives -0.353964753914; the target was stale since C145 and the suite runs that passed did not run this test (not in build_safe). Target updated in `geometry_moving1.dat`.

- **Found**: corpus A/B of the solver interface on omen. test-2026
  `geometry_moving1` on 4 threads misses its target `post_point_dof 10
  sigyy` -0.348913 (actual -0.353965, 1.4 %), with the pre-interface
  binary too (identical `.dbs`); the suite passes it on 1 thread and on
  16 (the `processors_maximum -yes` default of a 16-CPU machine).
- **Open**: round-off amplification (excavation with plasticity, as
  `materi_plasti_maximum_iterations_default1`) or a thread defect of the
  geometry_moving path (the released-load record is allocated before the
  parallel element loop). With the new default a 4-CPU machine fails this
  suite test.
- **Next**: 1 / 2 / 4 / 8 / 16 thread sweep of the final value; if it is
  smooth round-off, pin the test to `processors 1`, otherwise fix the
  race.

### C158. syssgi.cc lacks the F6 serial-call guard (F6 unit 1, 2026-12-07) — RESOLVED 2026-12-08

- **Resolution**: the same `!parallel_active` branch in syssgi.cc (code
  reading only; the SGI build cannot be compiled here).

- **Found**: independent verification of 99c6ba7 (odd/tasks/f6-multithread.md
  L7). F6 calls `parallel_contact()` directly (serially, `top.cc`), and
  `parallel_sys_next_of_loop()` gives the whole range when
  `parallel_active` is 0 in `sysposix.cc` (the Linux build) and
  `sysother.cc` (the serial build). `syssgi.cc` (the SGI `m_fork` build,
  makefile target with `SYS_FILE=syssgi`) was not changed: there a direct
  call would hand out the block of a stale `inext`, so contact would
  cover only part of the nodes.
- **Impact**: none on the Linux / serial builds; only if the SGI build is
  ever used again.
- **Fix**: the same `!parallel_active` guard in `syssgi.cc`, or drop the
  SGI build.
- **Severity**: LOW. **Effort**: small.

### C157. Hardening-soil relaxation at zero strain differs from the Professional (C151, 2026-12-06) — CLOSED 2026-12-08

- **Found** during C151: `hardsoil_kappa_iterations1` (one quad4, every velocity prescribed, initial sigxx -4, `group_materi_plasti_hardsoil 0 0.523599 10 0 0.9`, 10 steps) converted for the Professional (GNU-only init records dropped, `node_dof` vectors rebuilt by dof name): Professional kap 0.003002017, sigxx -1.333515, sigyy = sigzz -1.333243 for 1 to 20 iterations (mean stress -4/3 kept); GNU kap 0.00104991, sigxx -3.11898, sigyy -0.517426. The test header "no Professional oracle: zero field" came from the GNU `node_dof` layout. Cause not investigated (hardsoil return / gamma_p / volumetric plastic strain).
- **Measured 2026-12-06** (scratch c157): (1) the Professional reaches its end state in the FIRST step (one step of 0.05 and ten steps of 0.005 give the same kap 0.00300202, sigxx -1.33351), and that state is exactly the full relaxation of q from 4 to 0 with the E50 shear modulus (eppxx -2.6667/(2 x 384.6) = -0.003467, isochoric plastic strain, mean stress kept). It matches a yield function with gamma_p frozen at the step start: with Eur/E50 = 3 > 2 and gamma_p 0, f = q/E50/(1-q/qa) - 2q/Eur is positive for every q > 0, so the return can only stop at q = 0. The GNU hardens inside the return (gamma_p = start + own increment) and stops on f = 0 (q 2.6, kap 0.00105). The GNU plastic strain also has a small volumetric part (6.2e-5, psi 0), the Professional none. (2) Strain-driven isochoric plane-strain loading from isotropic -100 (exx = -eyy = 0.01 in time 1): both programs depend on the step size and not monotonically: Professional kap 0.00257 / 0.00230 / 0.00504 / 0.00228 for dt 0.1 / 0.01 / 0.001 / 0.0001, GNU 0.00357 / 0.00473 / 0.00615 / 0.00330 (20 iterations give the same as 3). Neither converges with dt, so the hardening-soil return needs its own investigation before choosing a side.
- **Severity**: MEDIUM (hardening-soil law). **Effort**: medium to large.
- **Resolution (2026-12-08, owner: "¿vemos qué cambia al meter C157?"):** five Professional behaviours measured (scratch c157b, relaxation probes with initial sigxx -4 / -20 / -40, Eur 3000 / 1500, psi 0 / 0.2, 8 initial-epph probes) and applied: (1) gamma_p = |eps1 - eps2 - eps3| of the step-start hardsoil plastic strain (not materi_plasti_kappa, no longer required); (2) purely deviatoric flow, psi ignored; (3) the yield function evaluated as q/E50 - (1 - q/qa)(2q/Eur + gamma_p), so a trial beyond qa is returned; (4) the E50/Eur switch with a 1e-10 relative tolerance (the Professional keeps the round-off switch: class D HARDSOIL-SWITCH-ROUNDOFF); (5) history dof named hshis. Relaxation = Professional to about 1e-4; `pro_other/hardsoil1` node 1 sigyy -368.81 (Professional -369.01, before -1812.4). Tests mhardsoil_plast, mhardsoil_gp0_off, hardsoil_kappa_iterations1/2 retargeted to the Professional values; new hardsoil_gammap_epph1, hardsoil_asymptote1, hardsoil_isochoric_switch1 (RED on the base).

### C160. `-spring2` solution differs from the Professional (GiD work, 2026-11-24) — CLOSED 2026-12-09 (= Professional)

- **Found**: while aligning the GiD writer (odd/tasks/gid.md:106, L12): "a
  spring2 solution difference GNU vs Pro noticed (not in scope)". Never
  filed; not characterised (model, records and values were not recorded).
  It postdates the C88 spring fix (2026-10-19).
- **Next**: rebuild a Professional probe with a `-spring2` (the GiD
  probes of odd/tasks/gid.md), measure, then decide.
- **Severity**: LOW. **Effort**: unknown.

- **Closed (2026-12-09):** characterised on the GiD probe model `control_print_gid_spring2_1` (quad4 + truss_beam 2-5 + spring2 5-6): node 5 disy 0.00412 / rotz 0 in the Professional 02-08-2026, 0.0485 / 0.0443 in the GNU. The model is a mechanism: the spring2 is axial only, so node 5 is free in y and in rotation (the Professional warns about the 2D beam rotations) and each program returns another null-space solution. Fixing node 5 in y, node_dof equals the Professional to 5e-12 (spring2 stretched, disx 0.00123792 at node 5); with the spring2 replaced by a truss_beam the two programs are equal too, and the Professional tests spring1/2/3/6 and conspr1/2/4/6/7 are equal to 1e-16. No spring2 divergence. Regression test `spring2_truss_beam1`.

### C161. `geometry_set` combined with `bounda_time` differs from the Professional (geometry_list work) — CLOSED 2026-12-09 (not reproducible, = Professional)

- **Closed:** Professional 02-08-2026 probes (geometry_list1 model, `bounda_dof 3 -geometry_set 0 -temp` with a set of a `geometry_point` or of a `geometry_list`, and the point itself; 1D bar with `-velx` and three `bounda_time` forms): every case equal, the time table applied. Regression test `geometry_set_bounda_time1`.

- **Found**: `ProjectDocs/manual-developer/geometry_list.md:99`: "in a probe
  the Professional gave `temp=1` everywhere (ignoring the time table)
  while the GNU gave 10; the same divergence appears with purely
  geometric set members, so it is a `geometry_set` difference". Not
  investigated.
- **Severity**: LOW. **Effort**: small/medium (probe, then decide which
  side follows the manual).

### C162. Professional `post_global` `*_summed` items not implemented — RESOLVED 2026-12-10

- **Resolved (rest, 2026-12-10):** `node_inertia` is filled at every node
  when the material inertia is applied: minus the lumped material mass
  times the acceleration of the velocity dofs, without the gravity share
  and without `node_mass` (`elem.cc` buffer, `general.cc` share, the
  `dof.cc` node-mass fill skipped). Professional 02-08-2026 probe c162 p:
  the nine records equal to 7 digits; no records without the inertia
  (q1, q2); node 5 = -8 times its acceleration with `node_mass 5 7. 7.`,
  with or without a user record (q3, q4). Test `node_inertia_materi1`.
  DIVERGENCES row C162-NODE-INERTIA removed. The probes found C179.

- **Resolved (part, 2026-12-09):** `post_node_summed`, `post_element_summed`, `post_group_summed`, `post_element_volume_summed`, `post_element_mass_summed`, `post_force_gravity_summed`, `post_node_dof_summed` on demand (= Professional 02-08-2026; `post_group_summed` class D C162-GROUP-SUMMED). Test `post_global_summed1`. Open: `post_bounda_force_summed`, `post_materi_inertia_summed` (zeros in every probe, meaning unknown).

- **Found**: only `post_force_edge_summed` and `post_group_volume_summed`
  exist (`database.cc:7923`, `:10476`); the rest of the Professional
  `post_global` family (manual 6.936: `post_bounda_force_summed`,
  `post_node_summed`, `post_group_summed`, `post_element_volume_summed`,
  ...) is not implemented
  (`ProjectDocs/manual-developer/post_force_edge_summed.md:50`,
  `ProjectDocs/manual-developer/post_group_volume_summed.md:14`,
  `SEGUIMIENTO-CONVERGENCIA.md:2860`). The GNU computes the two existing
  items on demand (DIVERGENCES POST-GROUP-VOLUME-ON-DEMAND).
- **Severity**: LOW. **Effort**: medium (one item at a time, each
  verified against the Professional).

- **Resolved (part, 2026-12-09, probe c162b):** `post_bounda_force_summed`
  is the sum of the `node_bounda_force` loads per principal dof. The
  Professional gives `5 3` with 5 / 5 on one node and -2 in y on
  another. Implemented in `bounda.cc` (= Professional; test
  `post_bounda_force_summed1`). `post_materi_inertia_summed` is the sum
  of `node_inertia` over the principal dofs. The Professional fills
  `node_inertia` at every node with the material mass inertia
  (`control_inertia_apply -yes`), while the GNU only fills it at `node_mass`
  nodes. Open: that `node_inertia` fill, then the sum.

### C163. `node_convection_apply`, `node_mesh` and `bounda_time_until_value` are parsed only — RESOLVED 2026-12-08

- **Resolution**: `node_convection_apply` and `node_mesh` implemented
  (general.cc / locate.cc, = Professional probes; mixed-element convection
  close, DIVERGENCES C163-NODE-MESH-MIXED); `bounda_time_until_value` is an error
  as in the Professional, which does not know it (follow-up the same day;
  the until rule of `_minimum` now compares raw values, = Professional). Tests
  `node_convection_apply1`, `node_mesh1`, `node_mesh_error1`,
  `bounda_time_until_value_error1`, `bounda_time_until_minimum_negative1`,
  `bounda_time_until_minimum_reached1`.

- **Found**: the three records are registered (`database.cc:7269`,
  `:7479`, `:420`) but no other source file reads `NODE_CONVECTION_APPLY`,
  `NODE_MESH` or `BOUNDA_TIME_UNTIL_VALUE` (grep of `*.cc`, 2026-12-08).
  Documented as pending in
  `ProjectDocs/manual-developer/node_additions.md:61`,
  `ProjectDocs/manual-developer/convection_apply.md:90` (manual 6.880) and
  `ProjectDocs/manual-developer/bounda_time_until_data.md:63-90` (the
  25-10-2023 Professional binary rejects the 3-value variant). An input
  using them runs without their effect and without a warning.
- **Severity**: LOW. **Effort**: small each (or a warning that the record
  has no effect).

### C164. `nonlocal_name` has no per-model gate; nonlocal neighbour buffer overflow — gate RESOLVED 2026-12-09, RESOLVED 2026-12-12

- **Resolved (gate, 2026-12-09):** `nonlocal_name` limits the averaged yield function to the named law (= Professional `validation_12` probes; tests `nonlocal_name_law1`, `nonlocal_name_other_law_error1`); without the record every law (class C NONLOCAL-NAME-OPTIONAL). Open: the `NONLOCAL_ITEM_SIZE` limit (a clean stop, not an overflow: `nonloc.cc` exits with "NONLOCAL_ITEM_SIZE in tochnog.h too small") on dense meshes such as `slope_nonlocal_refine`.

- **Found**: the GNU applies the nonlocal yield-rule contribution to every
  plasticity model (`plasti.cc`: `f += options_nonlocal * grad(f_n)`);
  `nonlocal_name` (manual 6.898) is accepted but no source reads
  `NONLOCAL_NAME` outside `database.cc` (`ProjectDocs/manual-user/nonlocal.md:34`,
  `ProjectDocs/manual-developer/nonlocal.md:38`, SEGUIMIENTO line 2150
  "PARCIAL"). Also pending there: the `NONLOCAL_ITEM_SIZE` (160) buffer of
  `node_nonlocal` overflows on dense meshes (`nonlocal.md:40`;
  `slope_nonlocal_refine` hits it, SEGUIMIENTO line 2743).
- **Severity**: LOW. **Effort**: medium (per-model gate; dynamic
  neighbour lists).
- **Averaging gap narrowed (2026-12-11, scratch `c164u`)**: the gap is
  not in the averaging weights. `validation_12` (kap at x = 1):
  | variant | GNU | Professional |
  |---|---|---|
  | as given (radius 0.2) | 0.0065144 | 0.0064733 |
  | uniform mesh h 0.01 | 0.0064983 | 0.0064309 |
  | radius 0.001 (own node only) | 0.0134727 | 0.0139967 |
  | no nonlocal records | 0.0148879 | 0.0148879 |
  | no nonlocal, no visco_power | 0.0934259 | 0.0934259 |
  The local model is equal; with a radius below the element size (no
  neighbour, fn = nodal f) both programs move away from the local answer
  and from each other. So the difference is in how the viscoplastic law
  takes the nodal f / fn (GNU `set_stress()`: `f = new_unknowns[fn_indx]`,
  the fn of the previous solve interpolated to the point and kept fixed
  in the return; `nonlocal_apply()` after each solve in `top.cc`). At
  the end of the Professional run fn equals f node by node (radius
  0.001); in the GNU it lags (0.146421 / 0.146345). Refreshing fn after
  the post-solve material pass (probe build) changes kap only 0.0134727
  -> 0.0134907: not the cause. Next probes: when the Professional
  evaluates fn inside a step (per iteration or per return iteration),
  and whether it mixes the local f into the return.
- **Order fixed (2026-12-11)**: `nonlocal_apply()` now runs before the
  element loop of every iteration and after the post-solve material pass
  (`top.cc`). Found with a one-element homogeneous visco bar (radius
  0.001): the GNU never yielded (fn -1 from the overshoot state fed the
  post pass), the Professional yields once with the fn of the elastic
  trial and overshoots to sigxx -8. Now equal to 1e-12, test
  `nonlocal_visco_order1` (RED old binary). A two-element bar no longer
  blows up (GNU kap 201 before, 0.0011627 now, Professional 0.0011111).
  `validation_12`: 0.0065694 coarse, 0.0061568 dense (Professional
  0.0064733 / 0.0060435); `nonlocal_dense1` and
  `materi_plasti_f_nonlocal_recovery1` targets re-derived. The remaining
  gap is the local visco tension law (C183): without nonlocal records the
  two-element bar already differs by 1 % (kap 0.0014114 / 0.0014266,
  dt 0.01, E eta dt 10: the Professional step is not converged there,
  class D C183-VISCO-RETURN since 2026-12-11).
- **Resolved 2026-12-12 (scratch `c164v`)**: the C183 attribution was
  wrong: the validation_12 plastic steps use dt 1e-4 (E eta dt 0.1),
  where the Professional return converges. A two-element softening bar
  (radius 0.001, dt 2e-4) reproduced the gap (kap 0.00108996 GNU /
  0.00111787 Professional; without nonlocal records equal) and a step
  trace showed the Professional yielding exactly one step later: it
  averages fn once per step from the nodal f of the previous step and
  keeps it through the iterations. `top.cc` now calls `nonlocal_apply()`
  before the element loop only at the first iteration. Bar, validation_12
  (0.006473318154) and its 600-element variant (0.006043461191) equal the
  Professional to 1e-12; tests `nonlocal_fn_step1` (new, RED old binary),
  `nonlocal_name_law1` and `nonlocal_dense1` (targets = Professional).

### C165. A nested `parallel_sys_routine()` call deadlocks (F6 pool verifier, 2026-12-07) — RESOLVED 2026-12-08

- **Resolution**: thread_local recursion guard in sysposix.cc; the nested
  call runs serially in the worker. RED: old binary hangs (rc 124). Test
  `pool_nested_exit_error1`. Seen: that error exit writes no
  `post_point_dof` (multithread_correctness dev manual, Pending).

- **Found**: independent verifier of `9f9e87c`
  (odd/tasks/f6-multithread.md L10), documented in
  `ProjectDocs/manual-developer/multithread_correctness.md:147`: a
  `parallel_sys_routine()` call from inside a worker waits for itself. The
  only path found is `exit_tn()` (miscel.cc) running `post()` when
  `post_stale` is set, reached from the 1D configuration errors in
  `elasti.cc` / `plasti_i.cc` inside the element loop (needs
  `control_post_apply -no`). Latent: no corpus input reaches it.
- **Fix**: a recursion guard that runs the routine serially in the
  calling worker.
- **Severity**: LOW (hang on an input error path). **Effort**: small.

### C166. `mdiprisco_hist` without an initial history aborts on an assert instead of an input error (F5 verifier, 2026-11-05) — RESOLVED 2026-12-08

- **Resolution**: Professional 02-08-2026 (`other/diprisc1` without the chi
  reset) stops with "Error, illegal history variables for
  GROUP_MATERI_PLASTI_DIPRISCO"; `plasti_rule` now prints the same message
  and exits with an input error. Test `diprisco_history_zero_error1`.


- **Found**: odd/tasks/f5-keywords.md:556: "the old text of mdiprisco_hist
  (without -yes) aborts at plasti.cc:485 (assert tmp!=0.) instead of a
  clean error". The assert is now `plasti.cc:789` (`tmp =
  array_size( prisco_chi )`, `assert( tmp!=0. )`): a zero initial di
  Prisco history tensor reaches it; `check.cc` only checks that
  `materi_history_variables` or `materi_plasti_diprisco_history` is
  declared (`check.cc:748-765`). Not re-run (code reading, 2026-12-08).
- **Fix**: an input error when the di Prisco history starts at zero.
- **Severity**: LOW. **Effort**: small.

### C167. `control_print_database` values other than `-yes` / `-separate_*` write `tn.tmp` silently — RESOLVED 2026-12-08

- **Resolution**: Professional probes: `-no` prints nothing, `-yes`,
  `-everything`, `-node` stop with "Error detected for data item :
  control_print_database". `top.cc` now prints nothing for `-no`, keeps
  `-yes`/`-separate_*`/`-restart`, and calls `db_error` for any other word.
  Tests `control_print_database_no1`, `control_print_database_value_error1`;
  class C row PRINT-DATABASE-RESTART.


- **Found**: `print_db.cc` `print_database()` writes any other value to
  `tn.tmp` instead of stopping with an input error
  (`ProjectDocs/manual-developer/control_print_database.md:14-15,34`;
  `database.cc` accepts any word for `CONTROL_PRINT_DATABASE`). The
  Professional rejects `-yes` itself (DIVERGENCES PRINT-DATABASE-YES).
- **Severity**: LOW. **Effort**: small.

### C168. `control_print_gmsh` writer gaps — PARTLY RESOLVED 2026-12-09

- **Resolved (rest, 2026-12-09):** `-prism15` / `-prism18` written (types 18 / 13, Professional node order), `node_force_edge` (sum of the force_edge values per node), the interface views (average times direction; class D C168-INTERFACE-VIEW-NODAL for the non-average ones), `node_boundary` of bar3 / tet10 meshes; quad6 / quad16 / bar4 are not written by the Professional either. Left: `node_bounda_force` (Professional record zero on the probe).
- **Resolved (part, 2026-12-09):** interface elements written as their side-1 entity, `node_boundary` of `-prism6` / `-quad6` meshes and without a written element (= Professional 02-08-2026, tests `control_print_gmsh_interface1`, `control_print_gmsh_interface_prism6_1`). Open (class B C168-GMSH-VIEWS): `node_force_edge`, `node_bounda_force`, the interface strain / stress views, `node_boundary` of bar3 / tet10, element types bar4, quad16 (as the Professional), continuum quad6, hex20/64, prism15/18, springs.

- **Found**: pending list of
  `ProjectDocs/manual-developer/control_print_gmsh.md:80-92`:
  `node_bounda_force` not written (no per-node record of the prescribed
  forces); `node_boundary` missing for element types without a side
  table (bar3, prism6, tet10, ...); post_calcul naming verified on one
  Professional probe only; element types not written: bar4, quad16 (as
  the Professional), quad6, hex18/20/64, prism12/15/18, springs,
  interfaces.
- **Severity**: LOW. **Effort**: medium.

### C169. `control_timestep_adjust_minimum_iterations -yes` (Professional default) has no effect — CLOSED 2026-12-09 (= Professional)

- **Found**: the record is registered (`database.cc:2790`) and read
  nowhere else; the Professional default is `-yes` but no rule is
  specified and no effect was observed in the Professional probes
  (`ProjectDocs/manual-developer/control_timestep_iterations_automatic_minimum_maximum_wished.md:38`).
- **Next**: a Professional probe where the iteration count falls below
  the minimum, to find the rule.
- **Severity**: LOW. **Effort**: unknown.

- **Closed (2026-12-09):** Professional 02-08-2026 probe c169: `control_timestep_iterations_automatic_minimum_maximum_wished1` with minimum / maximum / wished 2 5 4 and 4 8 6, each with `control_timestep_adjust_minimum_iterations -yes` and `-no`: the same 182 / 113 time steps, the same iteration count per step (no step ends below the minimum in either mode) and the same `.dbs` up to 1e-14 round-off. The record has no effect in the Professional either; the GNU accepting it without effect is equal.

### C170. `-trussbeam` generation of `control_mesh_truss_distribute_mpc` is not implemented — RESOLVED 2026-12-09

- **Resolved:** a `-truss_beam` is split into truss_beams with every principal dof tied (= Professional 02-08-2026 elements and ties; its Pardiso stops on them, class D row C170-TRUSSBEAM-PARDISO). Test `truss_distribute_mpc_trussbeam1`.

- **Found**: the manual "special option" (no record defined) to generate
  truss-beams instead of trusses is not implemented
  (`ProjectDocs/manual-developer/control_mesh_truss_distribute_mpc.md:98`).
- **Severity**: LOW. **Effort**: small/medium (the record is not defined
  in the manual; probe the Professional first).

### C174. `control_print_node` file per print differs from the Professional (C139 probe, 2026-12-08) — RESOLVED 2026-12-09

- **Resolved:** files `<label>.<index %04d>`, rewritten by every print, `%.12e` values (= Professional 02-08-2026, probe c174). Test `control_print_node_file1`; the Sprint 11 `cpn*` checks read the new names.

- **Found**: Professional 02-08-2026 `control_print_node 0 -node_dof_calcul -ve0x_sig` with two prints (t 0.5, 1) writes one file `ve0x_sig.0000` holding the last print; the GNU appends both prints to `ve0x_sig.0` (the second block equals the Professional file).
- **Severity**: LOW. **Effort**: small/medium (probe the numbering of the Professional file, `.0000` per print or per index, then follow it).

### C175. `post_node` record length 4 rejects a range (bounda_time_until probes, 2026-12-08) — RESOLVED 2026-12-08

- **Resolved:** `post_node` length `DATA_ITEM_SIZE`, node ranges expanded in `post()`; 12 forms equal to the Professional 02-08-2026. Test `post_node_range1`.

- **Found**: `post_node 0 -node_rhside -sum -ra -from 2 -to 2 -ra` stops in the GNU with "Length too small of : post_node" (data_length 4); the Professional 02-08-2026 accepts it.
- **Severity**: LOW. **Effort**: small (lengthen the record, check the consumer reads a range).

### C173. Element-target contact on a fixed mesh drops the prediction after iteration 1 (B1 verifier, 2026-12-08) — RESOLVED 2026-12-08

- **Resolution**: worse than described: on a fixed mesh the element-target
  contact never acted (iteration 2 lost it and its solve overwrote
  iteration 1). `contact_predict[idim]` now drives the contacter, target
  and target-side coordinates; test `contact_element_target_fixed_mesh1`
  = Professional 02-08-2026 (node 10 vely -95.0951, before -100).


- **Symptom**: since B1 (`be61ac6`) the geometry-target branch of
  `parallel_contact` tests node + `vel*dtime` in every iteration on a
  `-fixed_in_space` direction without `materi_displacement`. The
  element-target branch still uses `cont_coord`, which carries the
  prediction only in iteration 1, so with several equilibrium iterations
  per step the two branches disagree on a fixed mesh.
- **Proposed fix**: build the prediction where `cont_coord` is set
  (contact.cc ~195-205) so both branches share it; measure against the
  Professional with `contact_target_element_group` on a fixed mesh and
  `control_timestep_iterations` > 1 first.
- **Related**: a `geometry_node_type` override re-reads the stored node and
  ignores the predicted position (by design of `-node`); `geometry_exclude`
  is tested at the stored node, the same as the Professional (verifier
  probes P4/P4b).
- **Severity**: **LOW**. **Effort**: **small**.

### C172. 2D contact against `geometry_line`: the Professional gives no contact in sfnet `contac3` (B1, 2026-12-08) — CLOSED 2026-12-08 (class D)

- **Resolution**: manual 6.106 gives the 2D line normal as e3 x (point 1 -
  point 0), here -x: the nodes at x 1.01 penetrate and the GNU follows the
  manual. The Professional 02-08-2026 gives no contact with either point
  order and contact only with `contact_target_geometry_switch -yes` (then
  = GNU without switch to all printed digits): its normal does not follow
  the point order. DIVERGENCES class D C172-GEOMETRY-LINE-NORMAL; no GNU
  change. Probes: scratch c172 (base, reversed, switch, reversed+switch,
  tolerance 2e-2).


- **Symptom**: sfnet `contac3` (one quad4, nodes 2/4 start at x 1.01, 0.01
  beyond `geometry_line 1 1. -1. 1. 2. 1.e-1`, friction 0.1, target node 4
  sigxy -0.001). The Professional 02-08-2026 (records renamed to
  `bounda_dof`, `contact_plasti_friction`, `contact_target_geometry`)
  gives velx ~1e-14 and zero stress on a fixed and on a `-follow_material`
  mesh: no contact. The GNU pushes the nodes out (`-follow_material`:
  sigxx -0.00985, sigxy -0.0010, target met since B1).
- **Not caused by B1**: the GNU base binary also made contact (fixed mesh
  sigxx -0.28, `-follow_material` sigxy +0.00094).
- **Open**: whether the Professional orients the `geometry_line` normal
  the other way (the node would then be outside) or skips nodes that start
  inside. Probe: same input with the line reversed (`1. 2. 1. -1.`) and
  with `contact_target_geometry_switch -yes`.
- **Also**: on the default fixed mesh `contac3` now misses its target
  (sigxy +0.0019): the input was written for the old moving mesh, like the
  B13 inputs.
- **Severity**: **LOW**. **Effort**: **small** (probe).

### C171. `materi_plasti_hardsoil_history` and `materi_stress_pressure_history` share one dof (C157 verifier, 2026-12-08) — RESOLVED 2026-12-08

- **Resolution**: the Professional keeps two dofs (hardsoil1 with both
  records: hshis = stres_pres_his = 189.7098). `hshis_indx` is now separate
  from `sph_indx` (input.cc, dof.cc, top.cc, stress.cc). Test
  `hardsoil_stress_pressure_history_both1` (before: hshis kept -100).
  Residual: the GNU updated hshis outside a hardsoil material
  (DIVERGENCES HSHIS-NON-HARDSOIL), resolved 2026-12-18: hshis is an
  integration-point state of the hardsoil groups (materi.cc), test
  `hardsoil_history_non_hardsoil1`.


- **Found**: both records set the same `sph_indx` (`input.cc:530` and
  `input.cc:727`), so with both declared the dof belongs to whichever is
  declared last and the first-declared history stays 0. `check.cc`
  (lines 1060-1063) does not reject the combination.
- **Fix**: an input error for the pair (or separate indices).
- **Severity**: LOW. **Effort**: small.

### C150. Keyword values stored in double records shift with the enum (round 3 verifier, 2026-11-27) — RESOLVED 2026-12-08 (with C91)

- **Resolved:** `print_db.cc` prints the switch of a one-value `force_element_edge_water` as `-yes` / `-no` (Professional 02-08-2026 prints `force_edge_water  10  -yes`); the input reads it back through the same switch path. The only DOUBLE record taking a keyword is this one (`input.cc`). Test `force_edge_water_dbs_keyword1`.

- **Found:** the independent verifier of round 3: `force_element_edge_water` stores the switch keyword as its negative enum number in a DOUBLE record (input.cc), so `phreatic_static_submerged1.dbs` prints -1467 before C116 and -1468 after it (C116 added `GROUP_MATERI_PLASTI_TENSION_NORM` to the enum). The result is unchanged, but a `.dbs` written by an older binary decodes to another keyword when read back. Pre-existing: any new enum entry shifts these values. Not a Professional difference.
- **Severity:** LOW. **Effort:** small (print the keyword name instead of the number, or a fixed code).

### C149. `mpc_element_group` with a tet4 master ties no node outside the element (round 3 verifier, 2026-11-27) — CLOSED 2026-12-04 (class D residual)

- **Found:** the independent verifier of round 3: a node 3.e-4 outside a face of a tet4 master, or at (-0.0002, -0.0002, -0.0002), is not tied by the GNU even with `mpc_element_group_eps_iso 0.1` (`point_el()` rejects it before `mpc_inside_weights()`); the Professional 02-08-2026 ties it and does not clamp (0.1003 0.5 0.0003 0.3994). Pre-existing (equal at 232e30a).
- **Severity:** LOW. **Effort:** small (barycentric acceptance with eps_iso for tet4 / tet10, then decide the clamping).
- **Resolution (2026-12-04, owner: "si" to the consistent rule):** Professional 02-08-2026 random probes (3000, eps 1.e-3 and 1.e-2): it computes L1..L3 from unsigned volumes and L4 = 1 - L1 - L2 - L3, sets negatives to zero, renormalizes and accepts when that point is closer than `_eps_iso` times the shortest edge (model exact). Outside a face opposite node 1, 2 or 3 the node is mirrored inside (the C149 factors 0.1003 0.5 0.0003 0.3994) with half the window. The GNU now applies the tria3 rule (C148-TRIA3-WINDOW, = Professional) to the tet4: signed barycentric coordinates, clamped and renormalized, same window. The face-dependent Professional behaviour is the class D row C149-TET4-UNSIGNED-VOLUME. Test `mpc_element_group_eps_iso9`. tet10 not changed (point_el window; no node outside tied), not measured.

### C148. `mpc_element_group` factors of an outside node on a distorted quad4 master (round 3 verifier, 2026-11-27) — RESOLVED 2026-12-04 (tensor masters; tria3 window open)

- **Found:** the independent verifier of round 3: master quad4 (0,0) (0,1) (1.2,-0.1) (1,1.3), `_eps_iso 1.e-3`: the GNU (C127) clamps the isoparametric coordinates (node 103: 0.5 0.5; node 115: 0.49997 0.50003; node 121: 0.9998 0.0002), the Professional 02-08-2026 gives 0.49996 0.50004, 0.50001 0.49999, 0.99969 0.00031, closer to a projection normal to the edge. Equal on parallelogram masters. With eps 1.e-2 the Professional factors of an interior point also drift slightly.
- **Severity:** LOW. **Effort:** unknown (find the Professional projection).
- **Resolution (2026-12-04, owner: "si" to converging):** ten Professional 02-08-2026 probes (distorted, sheared, scaled and rectangular quad4, quad9 2 x 1, distorted hex8, corner regions). The Professional accepts a node outside a tensor-product master when its Euclidean distance to the element is below `_eps_iso` times the shortest distance between neighbouring element nodes (1 on the unit and the distorted quad4, 1.5 on a 1.5 x 3.16 parallelogram, 10 when scaled by 10, 0.5 on a quad9 with mid-side nodes), and ties it at its closest point (iteratively, within 5.e-5). The GNU accepted only |iso| <= 1 + eps (half the window: nodes 6.e-4 to 1.e-3 beyond a unit square were left untied) and used the clamped isoparametric location (up to 7.e-5 off the closest point on a distorted master). `mpc_inside_weights()` now uses the exact isoparametric location inside and the `mpc_closest_tensor()` closest point with that window outside; a containing element wins over an accepting one. Same node sets as the Professional in all ten probes. Tests `mpc_element_group_eps_iso5` (distorted quad4), `_eps_iso6` (unit square and corner), `_eps_iso7` (quad9). Residual: the tria3 window (Professional about 7.5e-4 to 9.e-4 beyond a unit right triangle, varying along the edge; GNU 1.e-3; factors equal), DIVERGENCES C148-TRIA3-WINDOW. **Tria3 residual resolved 2026-12-04:** the Professional window is the distance to the renormalized barycentric point (negatives set to zero) below `_eps_iso` times the shortest edge; the point lies on the ray from the opposite corner, so the window narrows near an acute corner (5025 probes, exact). Same rule in the GNU since then; test `mpc_element_group_eps_iso8`.

### C147. `mpc_element_group` with a quadratic master element (C127 probes, 2026-11-27) — CLOSED 2026-12-04 (class D)

- **Found:** the C127 probe `mpc_element_group_eps_iso1` with the master element a tria6 (1 11 3 12 13 4, midside node 13 at 1 0.5): the Professional 02-08-2026 ties node 6 (1 0.5) to the corners 3 and 4 with 0.5 0.5, and a node at 1.0004 0.25 with 0.7501 0.2499 (the linear interpolation of the corner nodes); the GNU ties with the quadratic shape functions (node 6 to the midside node 13 with factor 1; 0.375 / 0.75 / -0.125 at y 0.25). The quadratic tie is the interpolation of the master element; the linear one is not compatible along a curved displacement field. Pre-existing, not caused by C127. Quad8 / quad9 / tet10 / hex masters not measured.
- **Severity:** LOW. **Effort:** unknown (decide; measure the other quadratic masters).
- **Resolution (2026-12-04, owner: "si, reclasifica a D y añade el test"):** quadratic patch test (E 1, nu 0, exact equilibrium field velx = -a y^2/2, vely = a x y, quadratic along the interface; slave quad9 mesh with nodes halfway along the master side segments; outer boundary prescribed). quad9 master: GNU and Professional exact (1e-19). tria6 master: GNU exact, Professional velx error 1.25e-4 (the whole quadratic part) and nodal stress error 2.1e-4. The Professional linearizes only the tria6 master and fails the patch test; the GNU is kept (class D). Tests `mpc_element_group_quadratic_master1` (tria6) and `_master2` (quad9). quad8 / tet10 masters not measured.

### C146. `control_print_database -separate_index / -separate_sequential` are not implemented (C124 probes, 2026-11-27) — RESOLVED 2026-12-03

- **Found:** `delete_geometry_direct2` with `control_print_database 0 -separate_index` or `-separate_sequential`: the Professional 02-08-2026 writes `d_0.dbs`, or `d_0000.dbs` .. `d_0003.dbs` (one per step). The GNU `print_database` (print_db.cc) only names a file for `-yes` (`<base><icontrol>.dbs`); any other value writes `tn.tmp`, with no error. Pre-existing.
- **Severity:** LOW. **Effort:** small (file names in print_db.cc, as the other `-separate_*` printers).
- **Resolution (2026-12-03):** `print_database()` writes the `-yes` contents to `<base>_<index>.dbs` (`-separate_index`, overwritten at every step of the index) or `<base>_<counter, 4 digits>.dbs` (`-separate_sequential`, one per print), = Professional 02-08-2026 probes and manual 6.265. Tests `control_print_database_separate_index1`, `control_print_database_separate_sequential1`. The Professional rejects `-yes`, which the GNU keeps (class C PRINT-DATABASE-YES).

### C145. Slow deletion with gravity: displacement of a node of the partially deleted elements (C124 probes, 2026-11-27) — RESOLVED 2026-12-04

- **Found:** `delete_geometry_direct2` plus `group_materi_density 0 2.` and `force_gravity 0 -10.` (elements 1, 2, 5, 6 at `element_delete_factor` 0.4). Node 7 (1,1), shared only by those four elements: GNU vely -2.8e9 / -5.2e9 / -7.2e9 / -8.8e9 per step, Professional 02-08-2026 vely -740 (disy -184). `element_rhside_delete` and `element_delete_factor` equal the Professional; the other nodes agree. Pre-existing (the pre-C116 binary gives the same -8.8e9). Not investigated (see the stiffness scaling of `delete_factor_element_matrix_scaling`).
- **Severity:** LOW. **Effort:** unknown.
- **Resolution (2026-12-04, = Professional 02-08-2026):** node 7 lies only in deleted elements, whose matrix is zero, so its solver equation has no stiffness. (1) `so.cc`: a diagonal below `EPS_MAT` becomes the time increment instead of 1e-8 (Professional: velocity increment = load/dt, for dt 0.05 / 0.1 / 0.2, independent of E). (2) Stiffless equations follow the Professional's iteration rules: no update in the first iteration of a step, velocity reset to 0 in the first step of a control index that follows another one, no update in the second iteration of the step that freezes a released load. (3) `elem.cc`: the released load is frozen at the start-of-step state (zero element velocity); before, the step predictor froze about twice the stress force, and a deletion after a loaded step was off by 0.14 in node 3 disx. (4) `top.cc`: default iterations 3 with `control_mesh_delete_geometry`. 19 probes equal to 5e-10. Tests `delete_gravity_stiffless1`, `delete_released_load_state1`, `stiffless_dof_control_start1`.

### C144. Plastic `global_element_dof_apply -no` differs from the Professional (C93 probes, 2026-11-27) — CLOSED 2026-11-29 (class A, with C136)

- **Measured**: quad4 cantilever 4x2 in bending, `-updated_linear`,
  `group_materi_plasti_vonmises 0 0.5`, tip `vely` -0.05 in 5 steps:
  `post_element_force` shear GNU -0.070768, Professional -0.060174 with
  `-no`; with `-yes` both -0.073680. The nodal stresses differ as well
  (node 1 sigxx -1.445 against -0.720), so the difference is in the `-no`
  solution, not in the section device. Elastic `-no` is equal. Related:
  C136 (elastic hex27 `-no`). DIVERGENCES `C144-GEDA-NO-PLASTIC`.
- **Severity**: LOW. **Effort**: unknown.
- **Resolution (2026-11-29, owner "si")**: same mechanism as C136. Step sweep (same final tip displacement, inputs without `materi_displacement`, which the Professional rejects with `-updated_linear`): with `-yes` GNU = Professional (shear -0.0739 / -0.1175 / -0.1736 / -0.1788 at 5 / 10 / 20 / 50 steps, converging); with `-no` neither program converges (GNU -0.0709 / -0.0942 / -0.1033 / -0.0825, Professional -0.0600 / -0.0774 / -0.0789 / -0.0562) because the plastic history is projected to one value per node every step. Merged into the class A row C136-GEDA-NO-NODAL. Guard `global_element_dof_apply_plastic1` (`-yes`, = Professional).

### C143. Contact spring friction slip differs from the Professional (LINCALC probes, 2026-11-26) — DECIDED 2026-12-09 (class D C143-CONTACT-SPRING-ORIGIN)

- **Found:** `contact_spring_3d_direction1` (conspr, direction 1 1 1,
  stiffness 0.25 0.25, top pushed down) with
  `group_contact_spring_plasti_friction 1 1.e-3` (the springs slide):
  node 1 velz -1.172 in the GNU, -1.238 in the Professional 02-08-2026
  (-1.198 / -1.238 with cohesion 1e-6). Without slip (friction 1e6, or
  `plasti_apply -no`) both give -0.5. Not caused by LINCALC; not analysed.
- **Severity:** LOW. **Effort:** unknown.

- **Decided (2026-12-09):** the friction slip converges to the same value in both programs (50 iterations per step: node 1 velz -1.171317139698 Professional, -1.17131713944 GNU); the -1.172 / -1.238 of the probe were 2-iteration values. The cohesion difference is the orientation of the user direction: the GNU turns each spring from the side of its first node to the side of its second one (translation invariant), the Professional 02-08-2026 gives all springs the same normal and turns all of them when the mesh is shifted by -10 (a node without solid elements counts as a centroid at the origin), so spring 5 is in tension in the GNU and breaks at cohesion 1e-6. Professional-suspect: class D C143-CONTACT-SPRING-ORIGIN. Tests `contact_spring_friction_slip1` (= Professional), `contact_spring_cohesion_orientation1` (GNU value).

### C142. `groundflow_flux_edge_normal`: GNU pressure 10 times the Professional (SINE0 probes, 2026-11-26) — DECIDED 2026-11-26 (class D GROUNDFLOW-FLUX-EDGE-DTIME)

- **Resolution:** the factor is the time step. The Professional 02-08-2026
  multiplies the edge flux by the `dtime` of the last step (dt 0.1 / 1 /
  0.01 give `pres` 0.1 / 1 / 0.01, a last control with dt 0.5 gives 0.5;
  permeability scales as 1/k, capacity 1 or 1e-3 changes nothing). Its
  nodal `bounda_force -pres` gives the dt-independent 1 as the GNU, and
  `condif_heat_edge_normal` is not scaled. Professional-suspect: the GNU
  keeps its value, class D GROUNDFLOW-FLUX-EDGE-DTIME. Test
  `groundflow_flux_edge_normal_dtime1`.

- **Found:** one quad4 `-groundflow` element, permeability 1 1, capacity 1,
  `pres` fixed on the left edge, `groundflow_flux_edge_normal 1 1.` on the
  right edge, ten steps of 0.1 (no gravity): node 2 `pres` 1 in the GNU,
  0.1 in the Professional 02-08-2026. With a `groundflow_flux_edge_normal_sine`
  frequency 0 amplitude 3 both scale by 3 (3 / 0.3), so the factor is in
  the flux or the permeability scaling, not in the sine. Not yet compared
  with the manual (6.566 / group_groundflow_permeability); may relate to
  the K09 head convention or a water-weight factor.
- **Severity:** LOW. **Effort:** unknown.

### C141. Prism6 interface normal stress differs from the Professional (C50 verifier, 2026-11-26) — RESOLVED 2026-12-03

- **Found:** a single prism pair with a converted `-tria3` interface (records identical to the Professional 02-08-2026) gives the compressed normal stress -1.0055 in the GNU and -1.1788 in the Professional. Baseline 273c565 gives the same GNU value, so it is not caused by C50; reported by the C50 verifier, not re-measured by the parent.
- **Severity:** LOW. **Effort:** unknown (prism6 interface integration or nodal split).
- **Resolution (2026-12-03):** re-measured on two stacked prisms (GNU -0.947, Professional -1.266). The interface integrates in the nodes in both programs; the difference is the `-prism6` SOLID rule (class A C75: interior points (2/3,1/6,1/6) in the GNU, triangle corners in the Professional), already visible without interface. With the prisms split into `-tet4` and the same converted interface the GNU = Professional to 1e-10 in displacements and normal stress. That probe exposed a real difference: the first tangent of a `-prism6` interface. The Professional takes t1 = (c0-c2)/|c0-c2| (edge from the third to the first side-1 node; its `element_interface_direction` on 13 triangle orientations), the GNU took c1-c0; with kt1 != kt2 the results changed. `interface.cc` frame block: tangent = -e2 for `-prism6`; quadrilateral faces were already equal (3 orientations). Tests `interface_prism6_tangent1`, `interface_prism6_tangent2`. Differential on the 24 3D interface / prism6 inputs: only `element_interface_intpnt_direction` of two `-prism6` inputs with isotropic shear changes. DIVERGENCES row removed.

### C140. 2D interface in pure shear: GNU shear stress 0, Professional -0.506 (C50 verifier, 2026-11-26) — RESOLVED 2026-12-03

- **Found:** 3-bar `-bar2` chain converted by `control_mesh_convert` (no group list), `group_interface_materi_elasti_stiffness 1000 1000`, `_plasti_tension_direct 0.5`, `-total_linear`, top edge moved 0.01 in x with the vertical fixed. Professional 02-08-2026 `element_interface_stress_average` = (~0, -0.5063), (~0, -0.6962), (~0, -0.5063); GNU (0, 0) on all three. Connectivity identical; baseline 273c565 and a pre-built interface give the same GNU (0, 0), so the cause is in the interface material (closed-state test at zero normal stress?), not in the conversion. Parent spot check reproduced it.
- **Severity:** MEDIUM (a sheared interface transmits no shear). **Effort:** unknown.
- **Resolution (2026-12-03):** the round-off normal strain of the sheared interface (4e-17) was above the default gap 0, so the GNU opened the interface (no stress). The Professional opens it only above a normal strain of 1e-12 beyond the gap (probes: closed at 9.2e-13 / 7.9e-13, open at 1.0e-12 / 1.2e-12, element sizes 1 and 10). `interface.cc` adds `INTERFACE_OPEN_TOLERANCE` 1e-12 to the gap; single pure shear probe GNU = Professional (shear 0.611111). Tests `interface_shear_closed1`, `interface_open_tolerance1`, `interface_open_tolerance2`. DIVERGENCES row removed.

### C139. GNU rejects the `post_calcul` item names as input (K12 verifier, 2026-11-25) — RESOLVED 2026-12-08

- **Resolved:** `target_item` / `control_print_node` accept the label words (`-ve0x_sig`) as the Professional 02-08-2026; an exact label prints one item in a file of that name; `-bogus_sig` stays unknown. Residual file naming filed as C174. Tests `post_calcul_item_name_input1`, `post_calcul_item_name_error1`.

- **Found:** `target_item ... -node_dof_calcul 8 -va0_sig` and `control_print_node -node_dof_calcul -va0_sig` stop with "I do not know : -va0_sig"; the Professional 02-08-2026 accepts both (the names of its `post_calcul_label`). The GNU accepts the slot number only. With `-materi_stress` as item, `control_print_node` writes the three `-privec` components appended in one `ve0_sig.N` file (the Professional rejects that form and uses `-ve0x_sig`).
- **Severity:** LOW. **Effort:** small/medium (register the item names, as the pure names `norx_sig` / `k0_sig` already are).

### C138. `MCALCUL` 20: more than 20 `post_calcul` items abort (K12 verifier, 2026-11-25) — RESOLVED 2026-12-08

- **Update 2026-12-19**: `MCALCUL_PAIRS` 300 = the Professional pair limit
  (probes: 300 pairs run, 301 stop with "Error detected for data item :
  post_calcul" in both programs; values = Professional to 1e-13 at 96, 111
  and 300 pairs). The Professional asserts above about 1000 values, the GNU
  runs them: DIVERGENCES C138-MCALCUL moved to class D. Tests
  `post_calcul_items_pairs300` / `_pairs301_error`.
- **Update 2026-12-17**: the limit of 95 values is gone: the nodal records
  grow when needed (`db_data_length_increase()`). Left: 95 input pairs, the
  Professional accepts 96 (DIVERGENCES C138-MCALCUL narrowed). Tests
  `post_calcul_items_many2` / `_many3`.
- **Resolution (2026-12-08)**: `MCALCUL` = `DATA_ITEM_SIZE/2` = 95 values (the most
  without resizing `POST_CALCUL_UNKNOWN_OPERAT`); 24 items now run. The
  Professional accepts at least 810: DIVERGENCES C138-MCALCUL stays open for
  more than 95. Test `post_calcul_items_many1`.

- **Found:** 24 items stop the GNU with "MCALCUL too small. Increase it in tochnog.h and recompile."; the Professional 02-08-2026 accepts them (probe k12 `g3`).
- **Severity:** LOW. **Effort:** small (raise the constant; check the record lengths that use it).

### C137. `sort()` of three equal principal values duplicates an eigenvector (K12 verifier, 2026-11-25) — RESOLVED 2026-12-08

- **Resolution**: `sort()` keeps the order when the three values are equal;
  three orthogonal vectors as the Professional (their directions differ in
  this degenerate case). Test `post_calcul_privec_equal1`.

- **Found:** `math.cc` `sort()` takes `min_indx == max_indx` when the three values are equal, so one eigenvector is copied twice: a hydrostatic stress gives `ve0 == ve2` in `post_calcul -privec` (probe k12 `hyd`); the Professional writes three orthogonal vectors. `failure.cc` uses only the values (not affected).
- **Severity:** LOW. **Effort:** small.

### C136. `global_element_dof_apply -no` with `-hex27` differs from the Professional (F5 T4 U9d, 2026-11-11) — CLOSED 2026-11-29 (class A)

- **Found:** the U9d probes (column of two `-hex27` under self-weight, `group_materi_memory -total_linear`, the input of `control_mesh_map1` without the map): with `global_element_dof_apply -no` the nodal stresses differ from the Professional 02-08-2026 by up to 1.8 (of 20), `-disz` of node 45 -0.019511 against -0.019367; with the default `-yes` the GNU equals the Professional (2e-12). Pre-existing, independent of `control_mesh_map`; manual 6.210 advises `-no` for the map (DIVERGENCES C136-GEDA-NO-HEX27).
- **Also (F5 T4 U9e, 2026-11-11):** a 2D column of two `-quad4` under self-weight (no remove record, binary before U9e) differs as well with `-no` (nodal stresses up to 1.16 of 15.5), equal with `-yes` (2e-11): not limited to `-hex27`.
- **Severity:** LOW. **Effort:** medium (compare the `-no` nodal averaging and element evaluation with the Professional on one hex27).
- **Re-measured (2026-11-29):** the old values were 2 steps. After 1 step `-no` = `-yes` = Professional in displacements (disz(45) -0.019301); then both programs drift with the number of steps under the constant load (GNU -0.019511 / -0.020074 after 2 / 50 steps, limit -0.0200737; Professional -0.019367 / -0.019917, limit -0.0199184), while `-yes` stays at -0.0193006. Cause: with `-no` each step starts from the stresses interpolated from one value per node, a projection of the discontinuous integration-point field that cannot be inverted; the step converges to the displacement for which the smoothed stresses are in equilibrium. The programs differ only in the projection: the Professional uses the lumped projection sum(N w sigma) / sum(N w) (exact at every `-quad4` node and the `-hex27` corners; mid-node rule not identified), the GNU the `-yes` output recovery.
- **Decision (owner, 2026-11-29):** class A (DIVERGENCES C136-GEDA-NO-NODAL). `-no` is approximate by construction; the integration-point stress from the element displacements (`-yes`) is the better approximation. With `control_mesh_map` the default `-yes` already projects the state to the nodes once per map and initialises the new integration points from them (`mesh_map.cc`, `ELEMENT_DOF_INITIALISED` 0), the scheme the owner proposed; `-no` is not needed for the map. Guard `global_element_dof_apply_steps1`. The plastic case C144 has the same mechanism (not measured).

### C135. Professional `other/map1` ring of `-hex27`: GNU displacement 6 % off (F5 T4 U9d, 2026-11-11) — CLOSED 2026-11-29

- **Found:** the Professional example `other/map1` (ring of 100 `-hex27`, `force_edge` on the top face, `bounda_dof` on the bottom): `-disz` of node 1245 GNU -1.7795e-05, Professional -1.9017e-05 (target -1.9e-5 +- 1e-6), with and without `control_mesh_map`. The linear phase (`-hex8`) equals the Professional (displacements to 1.6e-11 of 1.9e-5) and the hex27 column of `control_mesh_map1` too, so the cause is in the curved hex27 ring (face load distribution or stiffness). `control_print_gid -separate_index` also stops the GNU run ("Error detected in gid 6 printing", pre-existing). Not in the suite (DIVERGENCES C135-MAP1-RING).
- **Severity:** MEDIUM. **Effort:** medium (one curved hex27 with `force_edge`, compare `node_rhside` with the Professional).
- **Cause (2026-11-29):** the face load. The area of a `-hex27` face came from two flat corner triangles and a 3-node edge used its chord, so a curved side lost load (about 6.5 % on the 36 degree sectors of `map1`); the direction of `force_edge_normal` was the chord normal, degenerate on a curved `-hex27` face (no load at all). The Professional 02-08-2026 integrates quadratic sides consistently with 4 Gauss points (`node_rhside` of a curved quad9 edge to 1e-7) and lumps linear sides.
- **Resolution:** `area.cc` `quadratic_side_integrals` (3-node edges in 2D, the 9-node `-hex27` face): w_k = integral( N_k dA ) with 4 (4x4) Gauss points on the curved geometry; spatial factors stay at the nodes. `map1` disz(1245) -1.901754e-05 (Professional -1.9017e-05); `force_edge` on a curved quad9 edge and a curved hex27 face = Professional to 1e-10 (guards `force_edge_quad9_curved1`, `force_edge_hex27_curved1`). For `force_edge_normal` the owner chose the exact vector load p * integral( N_k n dA ) ("usa el esquema A, es más físico"), whose resultant is p times the projected area; the Professional overestimates it (class D row C135-EDGE-NORMAL; guards `force_edge_normal_quad9_curved1`, `force_edge_normal_hex27_curved1`). The normal supports keep the unit normal of the same integral. Differential against the previous build on the corpus inputs with quadratic elements and side loads: only these cases change (and `follow_material_end_moment1`, C154). `map1` is a Professional file and stays outside the suite.

### C134. `control_mesh_map`: the quadratic result is not the quadratic solution (F5 T4 U9d, 2026-11-11) — CLOSED 2026-11-11 (owner decision: keep the Professional behaviour)

- **Found:** with `control_mesh_map` (manual 6.210) the stresses of the linear solution are interpolated to the mid nodes and the integration points, and the quadratic calculation adds increments to them, so its result is not the result of a run with only the quadratic elements: on the column of `control_mesh_map1` a mid node displacement differs by 15 % (-0.01714 against -0.01491), on `other/map1` by 2e-5. The GNU equals the Professional 02-08-2026 (3.7e-9); the manual calls the linear solution a "first guess" for bicg, which suggests the quadratic answer. Owner question: keep (= Professional) or, for instance, start the quadratic step from the initial state and use the linear solution only as the bicg initial vector.
- **Severity:** MEDIUM (wrong answer by design for coarse meshes). **Effort:** medium.
- **Decision (owner, 2026-11-11):** keep the Professional behaviour. The linear solution holds no data for a
  quadratic interpolation either, and a user who wants the plain quadratic answer can restart the quadratic
  calculation by hand. Verbatim: "Creo que es mejor seguir al Pro en este caso".

### C130. bicg breakdown on the zero-stiffness nodes of partly deleted elements (F5 T4 U8, 2026-11-08) — RESOLVED 2026-12-09

- **Found:** the U8 runs of the Professional 02-08-2026 example `other/geometry_moving1` (`solver -matrix_iterative_bicg`): once elements are partly excavated (`element_delete_factor` between 0 and 1: frozen released load, no stiffness) the nodes that only belong to such elements have a zero stiffness row, the bicg solve breaks down and every iteration falls back to SuperLU ("Warning: iterative solver breakdown, system solved with the direct SuperLU"). 200 steps of the example take 180 s in the GNU; the Professional runs the 2000 steps in 245 s (serial). Pre-existing: the binary before U8 shows the same breakdown on a 2 x 2 quad4 probe with `control_mesh_delete_geometry_factor` (8 breakdowns in 8 iterations). The results are right (the SuperLU solution); the cost keeps `geometry_moving1` out of the build_safe suite.
- **Severity:** LOW. **Effort:** medium (give the dofs of nodes without stiffness a unit diagonal, or exclude them from the iterative system, as the direct solvers effectively do).

- **Resolution (2026-12-09):** `so_bicg.cc` `bicg_zero_diagonal_row()` gives a stiffless equation the replacement diagonal of the direct solvers (the time increment, C145) in the Jacobi preconditioner and in the operator (both the CSR and the element-by-element paths). Professional `other/geometry_moving1`: 2200 breakdowns -> 0, targets met, 74 s -> 70 s (the fallback no longer dominated the cost). Test `bicg_zero_diagonal_delete1` (old binary: 12 breakdowns). Manual bicg_zero_diagonal; DIVERGENCES row C130-BICG-ZERO-STIFFNESS removed.

### C129. `bounda_time` tables longer than 190 values (Professional earthquake examples, F5 T4 U7, 2026-11-08) — RESOLVED 2026-11-27

- **Found:** the U7 runs of the Professional 02-08-2026 examples `other/earthquake_1` / `_2` / `_3` (they use `mpc_geometry`): the GNU stops at input with "Error detected for data item : bounda_time / record 40". Their `bounda_time 40 include earthquake_*_acc.txt` reads 2500 accelerations (with `bounda_time_increment`), and `bounda_time` has `data_length` `DATA_ITEM_SIZE` (190). Pre-existing, not caused by `mpc_geometry` (the record is now consumed; `mpc2` checks it). The Professional runs them (targets `post_point_dof` -0.000161241, -1.14513e-06, 8.794e-04).
- **Severity:** LOW. **Effort:** medium (a longer data length for `bounda_time`, or a dynamic one; memory per bounda record, the time-table readers, then a check of the long earthquake runs against the targets).
- **Resolution (2026-11-27, owner: variable length for `bounda_time` only):** a fixed larger `data_length` was not viable (dense storage `data_length x (max index + 1)`; suite inputs use `bounda_time` indices up to 4143). `bounda_time` is now a `variable_length` item (database.cc): a record longer than `DATA_ITEM_SIZE` keeps its first 190 values in the dense slot (so `db_active_index` and every other item are unchanged) and the whole record in `db_long`; `db_dbl()` / `db_len()` return the whole record, `db()` GET refuses it with a message (fixed caller buffers), `db_delete_index` / `db_delete` clear it. `bounda()` copies the table through `db_dbl` into a buffer of its length; the record buffers of `input()` grow beyond `MLENGTH` (10000). Measured with the Professional 02-08-2026: it runs at least 100000 values (velx at t 999.5 = sin(999.5) = 0.456036, GNU equal); 2500 values with `include` and 2600 inline equal. A second defect was found on the way and fixed: the GNU ended the data part at the `end_data` of an included file (the records after an `include` were silently lost) and did not accept `include` inside a record (`bounda_time 40 include acc.txt`, the form of the earthquake examples); `include` is now handled inside `input_read_string()`, transparent as in the Professional. The `.dbs` with 2500 values reads back. Differential against the binary before (fa9d9d0) on the 1084 validation-suite inputs with `include` or `bounda_time`: no change (only wall-clock `time_at_start` and a `tn.tmp` race of the parallel run, equal when run alone). Tests `bounda_time_long1` (RED rc 1), `include_continue1` (RED velx 0, checked in the `.dbs`). The earthquake examples themselves are not in the repository and were not run.

### C128. Slow convergence of mpc ties of a stiff truss across an interface (Professional `truss13`, F5 T4 U7, 2026-11-08) — RESOLVED 2026-11-27

- **Found:** the Professional 02-08-2026 example `other/truss13` (a truss EA 100 split by `control_mesh_truss_distribute_mpc_exact` over two soft quad4, E 1, joined by a stiff interface, 1e10): with the default 2 equilibrium iterations the GNU gives the truss forces 3.866 / 6.134, the Professional 5 / 5 (the symmetric analytic answer); with 50 iterations the GNU gives 5.0000001 / 5.0000002. The same happens on the binary before U7 with the same mpc records written by hand, so the cause is the mpc solve (staggered tie map, DIAG-SOLVE-MIXTO §16/§21), not the generation. The test-2026 copy of `truss13` adds `control_timestep_iterations 20 50`.
- **Severity:** LOW. **Effort:** medium (mpc condensation with a direct-solver breakdown fallback; see the mpc notes in `mpc_node_apply`).
- **Resolution (2026-11-27):** the cause was the eligibility of the energy-consistent elimination in `mpc_node_apply()` (mpc.cc), not the solve: a tie was eliminated only when all its masters were free, and every `truss13` tie has a bounded master (velx of nodes 1, 5, 4, 8, vely of all nodes), so all stayed value-constrained and converged by a factor of about 0.48 per iteration (2.62, 3.87, 4.46, ... 5 at 50). A tie is now eliminated when its slave is free and at least one master is free; `solve()` already folds the slave row into the free masters only. All-bounded masters (mpc1) and a bounded slave (mpc8) stay value-constrained. GNU 4.9999982 / 5.0000018 with 1 iteration and 4.99999999993 / 4.99999999987 with 2, Professional 02-08-2026 4.9999974 / 5.0000026 and 4.999999999923 / 4.999999999877. Differential on the 64 validation-suite inputs with mpc records, `-veln` or truss distribution: only `truss13` changes. The test-2026 copy of `truss13` runs with the default 2 iterations again (RED on the binary before: rc 1, 3.866 / 6.134).

### C127. `mpc_element_group` factors of nodes slightly outside the master element (F5 T4 U6, 2026-11-08) — RESOLVED 2026-11-27

- **Found:** the U6 `mpc_element_group_eps_iso` probes: a node 4.e-4 outside a unit quad4 (8.e-4 in isoparametric coordinates) tied with `mpc_element_group_eps_iso 1.e-3` gets the extrapolated shape functions in the GNU (`mpc_weights_polish` solves x(iso) = point without clamping: -0.0002 -0.0002 0.5002 0.5002 on the four nodes), the Professional 02-08-2026 writes the clamped ones (0.5 0.5 on the edge nodes). Nodes slightly outside near a corner (1.0001 0 beside the corner 1 0) are not found by `point_el()` at all (finite-difference descent), the Professional ties them to the corner. Pre-existing: the default path (eps 1.e-4) has the same behaviour; U6 left it unchanged. DIVERGENCES C127-MPC-OUTSIDE-WEIGHTS.
- **Severity:** LOW. **Effort:** small (clamp the iso coordinates of an accepted outside node, as `mpc_closest_weights` does; changes the factors of existing inputs with such nodes by at most eps_iso).
- **Resolution (2026-11-27):** `mpc_inside_weights()` (mpc.cc) gives an accepted node the factors of the clamped location, measured on the Professional 02-08-2026 with 11 probes (quad4 and tria3 masters, eps 1.e-3 and 1.e-4, edge and corner): quad4 = clamped isoparametric coordinates (0.5 0.5; 0.75 0.25; corner factor 1), tria3 = negative barycentric coordinate set to zero and the others renormalized (0.5002 0.4998, 0.7501 0.2499). Tensor-product masters use the Gauss-Newton inversion `mpc_iso_invert()` (split from `mpc_weights_polish()`), which also finds the nodes near a corner that the `point_el()` descent missed. Equal on all probes except the acceptance itself (1.2e-3 outside with eps 1.e-3: the GNU follows the manual, DIVERGENCES MPC-ELEMENT-GROUP-EPS-ISO). Tests `mpc_element_group_eps_iso1` (now its records), `_eps_iso3` (corners), `_eps_iso4` (tria3). New: C147.

### C126. `control_mesh_remove -method3` is not implemented (F5 T4 U5c, 2026-11-08) — RESOLVED 2026-11-13

- **Found:** the U5 map: manual 6.229 `-method3` removes the elements whose nodes all have an mpc (`node_mpc`); `mesh_remove()` (delete.cc) accepts only `-method1` and stops with `Error: control_mesh_remove method must be -method1 or -method3.` for `-method3`, although its header comment names it. `-method1` also matches by node numbers (an element whose nodes are all nodes of one reference element), not by position inside the reference elements. Pre-existing (the user page already said "only -method1").
- **Severity:** LOW. **Effort:** small (`geometry_node_has_mpc`-style test on every node).
- **Decision** (owner 2026-11-13: "si, me parece correcto", implement the geometric `-method1` with `-method3`) and **resolution** (F5 T4 U9f, `mesh_remove.cc`): `-method1` locates every node of an `element_group_0` element by position in the active elements of the other groups (`point_el`, the `post_point` locator; each node in some reference element, boundary inside within about 1e-4 of the parametric range, `element_group_0` elements are no references, = Professional 02-08-2026 on 60 probes in 2D / 3D, linear / quadratic); `-method3` removes the elements whose nodes are all constrained nodes of `mpc_node_number` records (groups are an input error, = Professional). Curved quadratic references: DIVERGENCES REMOVE-METHOD1-CURVED (class D). Owner 2026-11-13 ("si, añadámosla y lo documentamos"): the integration points are tested too (DIVERGENCES REMOVE-METHOD1-INTPNT, class D). Tests `control_mesh_remove_method1_*`, `control_mesh_remove_method3_*`.

### C125. `point_el` has no `-prism6`; `force_element_edge` neither (F5 T4 U5a, 2026-11-08) — `point_el` RESOLVED 2026-11-08 (F5 T4 U5b); CLOSED 2026-12-09

- **Closed (2026-12-09):** the prism6 face tables of `area()` came with C46c (`bd1dbb0`, two passes: triangles, then quadrilaterals); `other/extrude2` runs and equals the Professional 02-08-2026 (sigxx -1, post_point disx -4.90106e-07 against -4.90106e-07, 7e-6 relative). Regression test `extrude2_prism6_force_edge1`.

- **Found:** the Professional `other/extrude2` (two tria3 and an interface quad4 extruded to prisms and a hex8, `post_point`, `force_edge`). Before U5a the GNU stopped with `Error: prism6 not available for force_element_edge.`; with the extrusion at its own control index the `post_point` of index 10 reaches `point_el()` first, which asserts (`Assertion name==-HEX64 failed`, rc 134): the function has no `-prism6` branch. Pre-existing for any prism6 mesh with a post point, force point or geometry point selection; the Professional runs extrude2 (sigxx -1).
- **Severity:** MEDIUM (abort). **Effort:** small for `point_el` (the prism15 Newton with the prism6 shape), medium for `force_element_edge`. Scheduled with F5 T4 U5b (`control_mesh_split_element_to -prism6`).
- **Resolution (part, F5 T4 U5b):** `point_el()` serves `-prism6` through the prism15 Newton branch with the linear shape; the Professional `other/prism6` (split to prism6, `post_point` sigzz 1) now runs. Open: the `area.cc` edge / face loads have no `-prism6` side table (mixed faces), so `other/extrude2` stops with `Error: prism6 not available for force_element_edge.` (severity LOW now, effort medium).

### C124. `element_delete_factor` is not printed by the GNU (F5 T4 U4, 2026-11-08) — RESOLVED 2026-11-27

- **Found:** `control_mesh_delete_geometry` with `control_mesh_delete_geometry_factor 0.2 0.6` over four steps on a 4x4 quad4 mesh: the Professional 02-08-2026 prints `element_delete_factor` 0.7 / 0.6 / 0.5 / 0.4 per step in the `.dbs`; the GNU keeps the record internal (`external[ELEMENT_DELETE_FACTOR] = 0`, database.cc) and prints nothing. The deletion itself agrees (same elements kept or removed). Pre-existing, not caused by U4. DIVERGENCES C124-DELETE-FACTOR-PRINT.
- **Severity:** LOW. **Effort:** small (mark the record external, check its value against the Professional per step).
- **Resolution (2026-11-27):** `element_delete_factor` and `element_rhside_delete` are external (database.cc), so the `.dbs` prints them as the Professional does. The factor equals the Professional per step (0.7 / 0.6 / 0.5 / 0.4, via `control_print`), and `element_rhside_delete` equals it with gravity (max 5.0, difference 0). Printing only the factor would break a run from the `.dbs` (a partially deleted element without `element_rhside_delete` stops with `Program error detected for data: element_rhside_delete`); with both the `.dbs` runs as input. Check in build_safe.sh after `delete_geometry_direct2`.

### C123. Default of `control_mesh_delete_geometry_projection_type` (F5 T4 U4, 2026-11-08) — DECIDED 2026-11-08 (class D, Professional-suspect)

- **Found:** manual 6.166 says a circle deletes "the total inner area of the circle radius plus its tolerance"; manual 6.173 gives `-project_exact` (edge only) as the default of the new record. The Professional 02-08-2026 always tests the circle edge, whatever the record or `geometry_projection_type` says. The GNU deleted the filled geometry before U4 and keeps that default (6.166); `-project_exact` / `-project_inside` follow 6.173. DIVERGENCES DELETE-PROJECTION-TYPE (class D).
- **Severity:** LOW. **Effort:** small (one default in `delete_geom`, delete.cc). 
- **Decision (owner 2026-11-08)**: keep the filled 6.166 default; deleting only the elements on the circle edge would leave odd, disconnected regions (DIVERGENCES DELETE-PROJECTION-TYPE, SEGUIMIENTO Descarte).

### C122. Time of the `-time_current` dependency diagrams and total-linear stress under a dependent stiffness (F5 T4 U3, 2026-11-08) — DECIDED 2026-11-08 (class D, Professional-suspect)

- **Found:** one quad4, nu 0, uniaxial strain rate 0.01, `group_materi_elasti_young` 1000 with `dependency_item -time_current` and diagram 0 2 100 300 (`-use`). The GNU evaluates the diagram at the end of the step (time_current + dtime), the Professional 02-08-2026 in the middle of the step: one step of 2 gives GNU E 300 / sigxx 6, Professional E 200 / sigxx 4; printed values with steps of 0.1 / 1 / 2 / 0.5 match t_start + dt/2 (295, 250, 200, 225). With a `-multiply` diagram 1 -> 0.3 by t = 1 and two steps of 1, `-total_linear` gives GNU sigxx 6 (= E(2) eps) and Professional 9.5 (= 650 * 0.01 + 300 * 0.01: the stress increments summed with the E of each step). The manual 6.406 is silent on the time inside the step; the analytic total-linear answer is E(t) eps (GNU). Pre-existing, not caused by U3; the U3 tests use diagrams constant after t = 1.
- **Severity:** LOW. **Effort:** small if the owner chooses the Professional time; the incremental total-linear behaviour would be a larger change.
- **Decision (owner 2026-11-08)**: class D, GNU kept (end of the step, analytic `E(t) eps`): easy to document and reproduce, no failures found (DIVERGENCES DEPENDENCY-TIME, SEGUIMIENTO Descarte).

### C121. Professional `other/hypo10.dat` misses its own target (T3 verifier, 2026-11-07) — CLOSED 2026-12-09 (class D ISA-EACC-RATE)

- **Found:** the end-of-T3 independent verifier: `hypo10` (Professional test, `group_materi_plasti_hypo_void_ratio_linear -yes`) target disx 9.84e-08; GNU 4.3e-09 at the T3 baseline 7101205 (when the record was the C118 alias) and -4.0e-09 now. Pre-existing gap, not caused by T3; not compared with the Professional binary yet.
- **Severity:** LOW. **Effort:** unknown.

- **Closed (2026-12-09):** re-run against the Professional 02-08-2026 binary: post_point disx GNU 9.81964646e-08, Professional 9.840452900e-08 (its target), 0.21 % apart; the C118 alias and the K14 ISA work removed the old -4e-09. The remaining gap is the ISA accumulated-strain rate of the class D row ISA-EACC-RATE (owner 2026-11-30: the Professional rate is about ten times the published one; with that factor the GNU reproduces the target). No GNU change.

### C120. `hyhis3` of the Niemunis visco law differs from the Professional (F5 T3 E3, 2026-11-07) — RESOLVED 2026-12-01

- **Found:** Professional `other/hypo6.dat` at t 1.e-3: Professional `hyhis3` 37.874 (nu 0.2) and 25.374 (nu 0.3); the GNU writes the size of the tangent M (68.77). Stress, void ratio and OCR (`hyhis5`) agree within 5e-5 relative. The Professional quantity is not sqrt(L::L) nor a simple multiple of it. Output only.
- **Severity:** LOW. **Effort:** unknown (definition of the Professional stiffness measure).
- **Resolution (2026-12-01, owner "si"):** Professional 02-08-2026 sweep on the `_visco1` relaxation (nu 0.1-0.4, mT, mR, rho 0 / 0.52 / 0.9994): `hyhis3`^2/fb^2 = 8 fac^2 alpha^2 + (bulk)^2, i.e. the size of M with the unsymmetrised identity delta_ik delta_jl (deviatoric part 8 alpha^2, not 5) and the intergranular term of the h:D >= 0 branch at D = 0 (the GNU took the h:D < 0 branch, `epid > 0`). `hypo.c niemunis_visco_rate()`: branch `epid >= 0` (as the von Wolffersdorff `mmat`), size computed with delta_ik delta_jl; M:D unchanged. = Professional to 1e-4 on relaxation, oedometric loading / unloading and simple shear. Tests `group_materi_plasti_hypo_niemunis_visco_stiffness1`, `_stiffness2` (RED on the base).

### C119. Plain di Prisco plasticity differs from the Professional by about 0.2 % (F5 T3 E2, 2026-11-07) — RESOLVED 2026-12-13 (was deferred class B 2026-12-10)

- **Found:** Professional `other/diprisc1.dat` shortened to t 0.004 (isochoric axisymmetric triaxial test, `group_materi_plasti_diprisco` loose data): GNU sigxx -27.9412835 / sigyy -60.4503648 / dipriscohis10 -192.722124, Professional 02-08-2026 -28.00644 / -60.55333 / -192.78848; with the dense data GNU -22.4487440 / -70.3140862, Professional -22.51099 / -70.44536. Pre-existing (the plain model was not changed); found while verifying `group_materi_plasti_diprisco_density`, whose tests compare the GNU with its own plain model.
- **Severity:** LOW. **Effort:** unknown (di Prisco return or history update).

- **Narrowed (2026-12-09, probe c119):** about half of the gap is time integration. Shortened diprisc1 (loose data), node 1 sigxx at dt 1e-5 / 2.5e-6 / 6.25e-7 / 1.5625e-7: Professional -28.00644 / -27.54264 / -27.42625 / -27.39712, GNU -27.94128 / -27.50959 / -27.40149 / -27.37445. The gap goes 0.065 / 0.033 / 0.025 / 0.023 and stays at about 0.08 %. Neither program is converged in dt at the original step. The iteration count (3 or 20) changes nothing. The two programs agree to 1e-9 in the first steps. The gap appears at the onset of plasticity (t 1e-4 to 5e-4) and then stays. The Lade elasticity alone (`group_materi_elasti_lade 1028 0.25 0.28` without di Prisco, t 0.004) differs by O(dt): sigxx Professional 16.37057 / 16.09453 / 16.06707, GNU 15.76053 / 16.03353 / 16.06097 at dt 1e-5 / 1e-6 / 1e-7. Both converge to the same limit, so the stress used for the Lade modulus within a step differs (`stress.cc` around line 1400, `C_matrix_lade` from `new_sig`). Remaining: the 0.08 % plastic plateau (di Prisco return or history update) and the Lade step scheme.

- **Lade part resolved (2026-12-09):** the Lade modulus is now evaluated
  with the end-of-step stress (local fixed point, `stress.cc`). The Lade
  rig alone now equals the Professional (16.37057389 / -606.41072125,
  test `group_materi_elasti_lade_step1`). On diprisc1 (dt 1e-5) the GNU
  now gives sigxx -27.98271 / sigyy -60.51819, against the Professional's
  -28.00644 / -60.55333: the gap fell from 0.065 to 0.024. The rest is a
  plastic plateau of about 0.022 at every dt. It is not the timing of the
  history update: evaluating f with the updated rc / chi / beta moves the
  result by less than 0.01. Remaining: the di Prisco return itself.

- **Return modulus resolved (2026-12-10, probe c119b):** the Lade
  modulus of a plastic point was the one of the elastic trial
  (`inc_ept`); it is now re-evaluated in the return with `inc_epe`
  (`stress.cc`). Node 1 sigxx minus the Professional after 1 / 2 / 10 /
  60 steps: before 2.3e-5 / 8.5e-5 / 2.4e-3 / 3.0e-2, now -5e-7 /
  -4.5e-6 / 1.4e-5 / 5.1e-3; at t 0.004 GNU -27.98700 (gap 0.024 ->
  0.019). Test `diprisco_lade_return1`. Findings for the rest:
  1. the di Prisco history laws (rc, chi, beta) reproduce the
     Professional increments to 10 digits from its own stress and
     plastic strain (both programs), so the history update is equal;
  2. the gap is the direction of the plastic strain increment: eppxx /
     eppyy increment ratio at step 20 Professional 0.417034, GNU
     0.417255; both lie beyond the gradient at the end-of-step stress
     (0.4207), the Professional about 5 % farther (gradient point
     extrapolated 0.228 vs 0.213 of the step stress change at step 20,
     1.31 vs 1.25 at step 60);
  3. not the source: the step-end history in the flow rule (moves the
     ratio the other way), a Lade modulus from the stress of the
     previous global iteration (2.2e-2 at t 0.004), the global
     iteration count.
  Remaining: how the Professional builds the point where it evaluates
  the flow direction.
  Dense data at t 0.004: GNU -22.49855 / -70.42735 (before -22.48379 /
  -70.39309), Professional -22.51099 / -70.44536. The three
  `group_materi_plasti_diprisco_density` tests (GNU self-consistency with
  the plain model, still equal to 1e-10) were retargeted.
- **Deferred (2026-12-10, owner decision, class B):** "ahora queda una
  diferencia pequeña. Déjala como clase B para analizar después". The
  remaining 0.07 % (plastic flow direction) stays documented in
  DIVERGENCES C119-DIPRISCO-PLAIN; the scratch probes of c119b give the
  starting point.
- **Flow-direction step (2026-12-13, owner "si"):** the remaining gap is
  the relative central-difference step of the flow direction
  (`plasti_rule` `GET_FLOW_RULE_GRAD`). Sweep on diprisc1 at t 0.004
  (loose): the shift from the 1e-5 result is exactly quadratic in the step
  (sigxx -0.00553 / -0.01415 / -0.02212 / -0.03185 / -0.04978 at 5e-3 /
  8e-3 / 1e-2 / 1.2e-2 / 1.5e-2, i.e. 221 eps^2); the Professional shift
  -0.0194 corresponds to an effective step of about 0.0094. One-sided
  differences are far off (-29.55 / -26.63); a stress norm over the 2D
  components gives -28.00533, the largest component -28.00155, the mean
  stress -27.99358: none is exact. Step 1 agrees to 6e-12 in the plastic
  strain. Applied: `EPS_SIG_DIPRISCO` 1e-2 (`plasti.cc`). diprisc1 sigxx
  gap 0.019 -> 0.0027 (loose), 0.012 -> 0.0023 (dense). Test
  `diprisco_flow_step1` (RED on the previous binary); the three
  `group_materi_plasti_diprisco_density` tests retargeted (GNU
  self-consistency). The 0.0027 residual stays DEFERRED (class B).
- **Resolved (2026-12-13, probe c119c):** the residual was the stress
  where the flow direction is evaluated, not the step. Evidence:
  1. Professional `plasti_rule` decoded (`objdump`, 0x52b3c0): the same
     di Prisco yield / flow functions and the same central differences,
     step `max(1e-8, 0.01 |sig|)` over the 9 components (only Professional
     plasticity enums 0x43e / 0x456 use 0.1; di Prisco is 0x435), then a
     `matrix_symmetrize` of the direction (no effect here).
  2. One-step probes from the Professional state after 19 steps
     (`control_reset_dof` of stress, plastic strain and 11 history
     values; the Professional reproduces its own run to 1e-11, does not
     depend on earlier steps, and depends on the global iteration count
     by 1e-7 only). eppxx / eppyy increment ratio: Professional
     0.4170339889, GNU 0.4170002308.
  3. Binary-patched Professional copies (the 0.01 constant at 0x3e97ee0
     set to 1e-5 / 1e-3 / 2e-2): its shift from 1e-5 to 1e-2 is 2.6976e-4,
     the GNU shift 2.6977e-4, so the step is equal and the "effective step
     0.0094" was a coincidence of the full run.
  4. The exact gradient of the Professional (1e-5 patch) is 0.4173037517;
     a python model of the GNU gradient gives 0.4173037467 at
     `sig_old + C_lade(sig_end) : inc_ept` (elastic trial with the Lade
     stiffness of the end-of-step stress) against 0.41727000 with the
     stiffness of the trial stress (the GNU before) and 0.41728007 with
     the start stress. The di Prisco gradient depends only on the stress
     and the normalised chi.
  Fix (`stress.cc`): a converged single-surface rate-independent return
  with Lade elasticity is repeated from the elastic trial with the
  stiffness of the returned stress until the unit flow direction changes
  by at most 1e-13 (`MAX_LADE_DIR_PASS` 50, `EPS_LADE_DIR` 1e-13). One
  step: ratio 0.4170339852 (Professional 0.4170339889). diprisc1 at t
  0.004, node 1 sigxx / sigyy / dipriscohis10: loose GNU -28.0064450 /
  -60.5533412 / -192.7884681, Professional -28.0064401 / -60.5533305 /
  -192.7884761; dense GNU -22.5109930 / -70.4453728, Professional
  -22.5109888 / -70.4453590. The rest (about 1e-5) is the return
  tolerance: after one step the Professional stops at f = -8.4e-7, the GNU
  at f = 1.9e-9 (both |f| < 1e-6). Tests `diprisco_plain_pro1`,
  `diprisco_plain_pro2` (RED rc 1 on the previous binary, tolerance
  5e-5); `group_materi_plasti_diprisco_density1-3` retargeted (GNU
  self-consistency, now = Professional plain model to 2e-5). DIVERGENCES
  row C119-DIPRISCO-PLAIN removed.

### C118. `group_materi_plasti_hypo_void_ratio_linear` was an alias of the pressure dependent void ratio correction (F5 T3 D3, 2026-11-07) — RESOLVED 2026-11-07

- **Found:** `db_number` mapped the Professional `group_materi_plasti_hypo_void_ratio_linear` (6.722: -yes linear void ratio change from the trace, -no exact from the determinant) to the GNU `group_materi_plasti_hypo_pressuredependentvoidratio`, so `-yes` switched on the pressure dependent initial void ratio correction. Professional `other/hypo11` without the Niemunis record: GNU sigyy -1.15668, Professional -1.019954 (the same with and without the record).
- **Resolution:** own record `GROUP_MATERI_PLASTI_HYPO_VOID_RATIO_LINEAR`, default -yes; -no uses (1 + e) det(I + d_eps) - 1 in `hypo.c`. GNU -1.0198992 / -1.0199336 (-yes / -no), Professional -1.019954 / -1.019924. Tests `group_materi_plasti_hypo_void_ratio_linear1`, `2`. 932c5f9

### C117. Exponential visco-plasticity without an active limit differs from the Professional (F5 T3 D2x, 2026-11-07) — CLOSED 2026-12-06 (residual class D)

- **Found:** 1D bar in compression (E 2, `group_materi_plasti_vonmises 0 1.`, `materi_plasti_f`, velx -1 over two steps 0.5 / 1) with `group_materi_plasti_visco_exponential 0 0.5 alpha`: alpha 0.1 GNU = Professional 02-08-2026 (eppxx -0.192164), alpha 2 and 10 (exponent capped at the limit) agree, alpha 1 GNU eppxx -1.0117 (f -0.9649), Professional -0.744133 (f 0.2324); alpha 0.01 GNU -0.337493, Professional -0.169173. With `materi_plasti_maximum_iterations 50` the GNU converges to -1.01561 (f below the yield surface) and the Professional moves to -0.563379, so it is not only the iteration cap: the GNU fixed point lambda = gamma (-p) exp(alpha f) overshoots. Found while verifying the exponential names and limit, whose tests use alpha 0.1 and the limited regime.
- **Severity:** LOW. **Effort:** medium (visco iteration scheme).
- **Partial resolution (2026-11-29, owner "si"):** root cause of the small-step difference: after a converged local fixed point with f > 0 the return restarted with lambda 0 and added another dt*lambda (rate-independent rule), doubling the flow; dt -> 0 gave eppxx -0.668 for any alpha (Professional -0.5154 alpha 1, -0.3553 alpha 0.1, which follows the fine-step integration of the law with p = |sigma|/3). `stress.cc`: a converged viscoplastic return ends the step (overstress kept). = Professional to 1e-6 at dt 0.1 / 0.01 / 0.001; `limit1/2` = Professional -0.453047 / -2.09391 (old targets were the GNU), `name3` = Professional -0.0795076 (old -0.159015). Tests `group_materi_plasti_visco_exponential_rate1/2` (RED rc 1 before). Differential on the 21 visco corpus inputs: only these tests change. Residual: the large-step alpha 1 case (GNU -1.0117, Professional not converged).
- **Residual resolved (2026-12-06, owner "haz lo que recomiendas con c117"), class D:** the large-step GNU value was the iteration-cap branch of a two-value cycle of the plain substitution lambda <- gamma (-p) exp(alpha f(lambda)) (lambda 1.0156 / 0.0643; -1.0117 at 10 iterations, -5.085 at 11). g(lambda) = lambda - rate(f(lambda)) is increasing, so the step has one root. `stress.cc` `set_stress()`: the substitution is kept while |g| halves and its value stays in the bracket [lambda with g<0, lambda with g>=0]; otherwise an Illinois regula falsi step (bisection fallback). The case converges to eppxx -0.8179868 for any cap from 10 on. The Professional 02-08-2026 does not converge (-0.973 / -0.976 / -0.979 / -0.997 / -0.993 with 10 / 50 / 500 / 5000 / 20000 local iterations): DIVERGENCES class D C117-VISCO-EXPONENTIAL. Tests `group_materi_plasti_visco_exponential_large_step1/2` (RED rc 1 on the base). Differential on the visco corpus inputs: only these tests change (see SEGUIMIENTO).

### C116. Two plasticity models in one group (tension + vonmises) differ from the Professional (F5 T3 D2, 2026-11-06) — RESOLVED 2026-11-27

- **Found:** 1D bar of `materi_plasti_visco_apply1` (E 2, strain 1.5) with `group_materi_plasti_tension 0 1.` and `group_materi_plasti_vonmises 0 0.8`: GNU sigxx 0.8283 / eppxx 1.0858, Professional 02-08-2026 sigxx 1 / eppxx 1; with `group_materi_plasti_visco_power 0 0.1 1.` GNU 2.6482 (= vonmises alone with visco), Professional 1.1987. Each model alone agrees (tension 1 / 1; vonmises 1.5333 / 1.5333; visco 2.6667 and 2.6482). The active-surface selection or the combined return of `plasti_rule` differs; found while verifying the per-model visco data (D2), which therefore uses single-model tests.
- **Severity:** LOW. **Effort:** medium (multi-surface return).
- **Resolution (2026-11-27):** not a combination defect. The rate-independent return (most violated surface first, then restart) equals the Professional when one principal stress is positive. The difference was the `group_materi_plasti_tension` surface: the GNU used the norm of the positive principal stresses, the Professional a Rankine cut-off (each principal stress <= sig_t, flow only along the ones above it). "Each model alone agrees" only held for one positive principal stress (equal biaxial: Professional 1 / 1, GNU 0.7071). `plasti.cc` now uses f = largest principal - sig_t (owner: follow the Professional, document the criterion: user page `group_materi_plasti_tension`). The viscous multi-surface case stays different: DIVERGENCES class D C116-VISCO-MULTI-SURFACE.
- **Option (2026-11-27):** owner: "creo que es mejor tener un flag para activar el criterio anterior y documentar el posible uso diferencial (suelos-materiales plásticos o metálicos)". GNU-only record `group_materi_plasti_tension_norm <group> -yes` restores the norm criterion (same results as the GNU before C116 on the 19 suite inputs with the tension record); DIVERGENCES class C TENSION-NORM; tests `group_materi_plasti_tension_norm1/2`.

### C115. `group_materi_plasti_bounda` wall detection broader than the Professional; missing wall laws and per-index factors (C114 verifier, 2026-11-06) — RESOLVED 2026-12-13 (was deferred class B 2026-12-10)

- **Found:** `group_materi_plasti_boundary_evaluate()` (`group.cc`) marks an element as on a wall when ANY of its nodes is velocity-bounded, whichever `bounda_dof` bounded it, and a listed value also matches element groups (legacy semantics). Professional 02-08-2026 (C114 verifier probe mc_bloc: `group_materi_plasti_bounda 0 3`, `bounda_dof 3 5 -velx`): only element 2 (node 5) is reduced (-25.5416 / -29.9571); the GNU reduces both elements (-20.7494 / -32.471).
- **Also:** the manual lists wall reductions for hardsoil, camclay (M), hypo (deviatoric increments) and the incremental tension (sigy, `_element_group`); the GNU has none. `group_materi_plasti_bounda_factor` takes one value; the manual allows one per listed index.
- **Severity:** LOW. **Effort:** medium (the detection change alters existing output of inputs listing a bounda index whose nodes are not the only bounded ones).
- **Partial resolution** (2026-12-09): `group.cc` detects the wall through `NODE_BOUNDED_INDEX` (only the listed records, no element-group match) and `plasti_wall_factor()` takes the factor of the matching position (the last one when the list is shorter). Professional 02-08-2026 probes c115 (two quad4, Mohr-Coulomb, compression + shear): detection pattern equal in four cases, the reduced element equal to an explicit group with phi and c times the factor in both programs; factors 0.5 0.9 / 0.9 0.5 / 7 3 orders equal. Tests `group_materi_plasti_bounda_index1`, `_group1`, `_factor_index1`. Left: the wall laws of hardsoil, camclay, hypo and the incremental tension.
- **2026-12-10:** tension resolved (= Professional): the tensile strength of
  `group_materi_plasti_tension` is multiplied by the wall factor (probe
  c115t, 1D bar: 0.666667, factors 0.5 0.9: 0.5), tests
  `group_materi_plasti_bounda_tension1`, `_tension_factor1`. Hypo narrowed:
  equal to the Professional up to t 0.01 of hypo1, gap near the critical
  state; four candidate rules refuted (per-substep reduction -828.08,
  scaled strain -860.57, reduced tangent -825.19, reduced phi_c -536.70;
  Professional -820.89). Left: the hypo rule near the critical state.
- **2026-12-10 (hypo, second pass):** the wall rule itself is not the
  gap. Evidence (scratch probes, Professional 02-08-2026):
  - Without a wall, hypo1 also leaves the Professional path at dt
    0.001: GNU - Professional sigyy +0.40 at t 0.010, -2.05 at t 0.026,
    +0.004 at t 0.040. The final values agree only because the 2%
    substep tolerance of `hypo.c` was calibrated on that final value.
  - At dt 0.0001 the gap with a wall (max -0.90) and the gap without a
    wall (max -0.72) have the same shape, so the deviatoric reduction is
    the Professional rule in the small-step limit.
  - The Professional converges in its iterations (-820.883 with 5 and 10
    iterations). Its wall result depends strongly on dt (-820.89 at dt
    0.001, -824.15 at dt 0.0001), more than the GNU result (-825.13,
    -824.83) and more than its own no-wall result (-862.93, -863.09).
  - One-step probes from the same Professional states (t 0.010 / 0.020 /
    0.030 / 0.039, reset sigxx sigyy sigzz hyhis0): with 10 substeps of
    0.0001 the GNU equals the Professional to 0.05 with and without a
    wall. With one step of 0.001 both cases differ (no wall at t 0.039:
    Professional -12.59, GNU -13.08), so the difference is in how one
    large step is integrated.
  - Refuted with a temporary build: no single substep tolerance (0.001
    to 0.03) fits both the wall (-820.89 needs about 0.008) and the
    no-wall (-862.93 needs 0.02) results. Reducing the deviatoric part
    inside each substep, before the tolerance check, gives -824.3 to
    -828.9 for every tolerance.
  - Left: the Professional scheme for integrating one large step of the
    von Wolffersdorff law (a base hypo item, not specific to the wall).
- **Decision** (owner 2026-12-10: "no parece excesivamente grande, y es un
  caso muy aislado. Si está documentado será algo a tratar en el futuro"):
  deferred as class B; DIVERGENCES WALL-DETECTION keeps the evidence.

### C114. Wall friction reduction: the GNU does not reduce the cohesion, and the direct Mohr-Coulomb paths ignore or default the factor differently (F5 T3 C2, 2026-11-06) — RESOLVED 2026-11-06

- **Found:** manual 6.687: for `group_materi_plasti_bounda` (and 6.699 `_element_group`, 6.733 `_mpc`) the friction angle phi, the dilatancy angle phi_flow and the cohesion c are reduced by the factor (default 2/3). Professional 02-08-2026 probes (t3/c2, two quad4, Mohr-Coulomb 0.5 1. 0., element 2 on the wall): node 5 sigyy -1.87260 = a group with phi and c both times 2/3 given explicitly (-1.87260); the GNU gives -2.81059 = phi reduced, c kept (-2.80894 in the Professional). `plasti.cc` reduces only phi and phi_flow (five sites: Mohr-Coulomb, its hardening/softening variant, Drucker-Prager, Matsuoka-Nakai and one more).
- **Direct paths:** `materi_direct_full_mc` (no plane normal) applies only the `_wall` records and ignores the factor (Professional: 2/3 by default, `mohr_coul_direct_mpc_total1` input: sigxy 0.0998 -> 0.06662); `materi_direct_cutoff` (plane normal) uses the factor with default 1 instead of 2/3.
- **Severity:** LOW. **Effort:** small code; it changes the existing output of every input with a wall reduction. The manual and the Professional agree (S2), so no owner decision is needed for the cohesion; the defaults of the direct paths also follow the manual.
- **Resolution:** `plasti.cc` reduces c with phi and phi_flow at the five Mohr-Coulomb-type sites; `stress.cc` `direct_wall_factor()` (bounda or mpc factor, default 2/3) on phi, c and phi_flow in both direct modes when no `_wall` record is given (the Professional applies no factor on top of `_wall` values). Probes: direct modes equal the Professional to all printed digits (sigxy 0.0799210 / 0.0800989), Mohr-Coulomb and hardening/softening -1.87283 (Professional -1.87260), Drucker-Prager -2.83937 (-2.83475); Professional `other/mohr_coul_direct8` node_dof identical. Corpus inputs with a wall reduction: only that one and the two `heat_exchanger_pile` timeouts. Tests `group_materi_plasti_bounda_direct1`-`3`, `group_materi_plasti_bounda_druck_prag1`; the `group_materi_plasti_mpc` targets moved to the Professional values. 397a3cb

- **Substepping study (2026-12-13, scratch c115y):** one-step probes of
  the Professional `other/hypo1` model (von Wolffersdorff, biaxial, reset
  -200, no wall), dt 0.001 / 0.005 / 0.02, 30 equilibrium iterations so
  that sxx = -200 in both programs:
  - With `materi_plasti_hypo_substepping -no` the GNU equals the
    Professional to 1e-8 (one forward Euler step), also over N global
    steps of dt/N; the law and its single-step update are the same.
  - With substepping, sigyy Professional / GNU (2 %) / converged (GNU
    tolerance 1e-4): -243.1259 / -243.0644 / -242.9999; -403.9751 /
    -402.7419 / -402.3025; -743.6399 / -738.4351 / -738.0018. The
    Professional is the coarser one, and its error grows faster with dt.
  - Fixed N uniform Euler substeps: the Professional lies between N 4 and
    5, near N 9 and near N 22; no integer N fits.
  - Variants of the GNU halving rule tried, none fits the three dt:
    tolerance 0.03 to 0.5, the norm of the substep start stress, doubling
    the substep after an accepted one (always, or when the increment is
    below half the tolerance).
  - With 1 equilibrium iteration the single-step results are far from
    equilibrium (sxx -527 / -520 at dt 0.02), so the earlier one-step
    comparisons mixed the tangent with the stress update.
  - Left: the Professional substep rule. It is not a uniform split and not
    the GNU halving with another tolerance. It is shared with C113 (Masin).
- **dt sweep (2026-12-13, scratch c115z):** the same one-step probe at 48
  log-spaced dt from 0.0005 to 0.03, error against a converged GNU run
  (tolerance 1e-5). Only dt up to about 0.0025 is clean; above it 30
  iterations no longer hold sxx at -200 (-1211 at dt 0.03), so the larger
  dt mix equilibrium error with integration error.
  - Both programs show the same bands, with jumps between dt 0.000649 and
    0.000708 and between 0.00130 and 0.00142. Inside a band the error
    grows as dt^2 in both (exponent 1.98 and 2.0), as expected for forward
    Euler with a fixed substep count.
  - The GNU equals uniform Euler with N 4, 8, 16 in the three bands, so
    halving doubles N. At each jump its error drops to about half.
  - The Professional matches no integer N. Its effective N (uniform error
    ratio) is about 2.9-3.0, 4.4-4.5 and 6.3-6.6 in the same bands, about
    x1.5 per band instead of x2. Its error drops only to about 0.8 at
    each jump.
  - Reading: the Professional seems to trigger on the same criterion (same
    jump locations) but subdivides less than a halving, probably with
    unequal substeps. Pro - GNU grows as dt^2 inside a band and more
    with each band.
  - Superseded by the next entry: the bands come from the error control,
    and the extra error comes from the void ratio, not from the split.
- **Professional scheme identified (2026-12-13, scratch c115v / c115f /
  c115o, temporary probe builds of `hypo.c`):**
  - **Step doubling:** the Professional tries a substep h, starting at
    the whole step. It computes one Euler step h and two Euler steps
    h/2, and accepts the two-step result when ||s(h/2,h/2) - s(h)|| <=
    1e-3 ||s(h/2,h/2)||. Otherwise it halves h. h does not grow again.
  - **Stored substep:** `hyhis1` holds h, which is twice the real
    substep. That is why there are always at least 2 substeps.
  - **Void ratio:** e = e0 + (1 + e0) eps_vol(step), computed once per
    step from the whole strain increment. Every substep uses it in the
    stiffness, and it is stored.
  - **Evidence:**
    - One-step probes at 46 dt from 2e-5 to 0.0025: equal to the
      Professional to 3e-6. Other step-doubling tolerances (1e-4, 3e-4,
      3e-3, 1e-2) give 0.03 to 0.35.
    - Full hypo1, with and without the wall, dt 0.001 and 0.0001, 1 and
      30 iterations: sigyy to 2e-5 over the whole path (GNU now: 0.7 to
      4.4), void ratio to 2e-10.
    - Professional `other/hypo1` node_dof: relative 2.5e-8 (GNU 7.8e-4).
  - **Ruled out on the way:**
    - The GNU 2 % increment check with a minimum of 2 substeps plus the
      per-step void ratio matches up to a step where the increment check
      accepts and the error estimate rejects (hypo1 step 14, -0.52).
    - Tolerance and reference-norm variants of the increment check.
  - **Scope:**
    - Covered: the plain von Wolffersdorff route (no intergranular
      strain).
    - Unchanged by the probe: `other/hypo2`-`4`, `6`-`10`
      (intergranular, Niemunis visco, Masin, ISA; probe skipped
      `iuseepi`). Whether they use the same control is open, and so is
      C113.
  - **Impact if adopted:** every von Wolffersdorff result changes. The
    2 % calibration of `hypo.c` is replaced. The C115 wall residual goes
    away (h_w = Professional to 2e-5).
- **Resolution (2026-12-13, owner "si, adelante con todas las rutas hypo",
  feature `odd/tasks/hypo-step-doubling.md` T1):**
  - `hypo.c` integrates with the Professional step doubling and the
    per-step void ratio. hyhis2 takes the midpoint over the accepted
    substep h.
  - `group_materi_plasti_bounda_hypo1` = Professional (-820.890156 /
    -820.890137). Test `hypo_step_doubling1`.
  - 12 hypo targets moved to the Professional values. Niemunis visco is
    equal to 2e-14, wolffersdorff_niemunis to 7e-8.
  - Left in the feature: the intergranular strain without ISA (T2), ISA
    (T3) and Masin (T4, C113). The exact void ratio
    (`void_ratio_linear -no`) differs by 1e-5 in hyhis0.
  - T2 (2026-12-13): the non-ISA intergranular strain is integrated once per
    step with the Professional scheme (`hypo_igs_step`, decoded from the
    Professional binary), `other/hypo2`-`4` equal to 5e-9. K14b reverted
    by the owner ("1 con previsión de luego ir a fase 2"): the dt 1e-3
    guard follows the Professional, a second-order scheme comes in T5.
  - T3 (2026-12-13): step-doubling acceptance = Professional `hypo_law`; ISA
    integrated with the Professional scheme. The Professional updates eacc
    ten times per step (ISA-EACC-RATE confirmed); the owner keeps the
    published rate ("Tasa publicada"). ISA-REYIELD comes from the scheme,
    now shared.
  - T4 (2026-12-13): the Masin laws go through `hypo_` with the same scheme
    (C113 resolved); MASIN-IGS-STEP follows the Professional (owner "Igual
    que K14b").

### C113. `materi_plasti_hypo_substepping -no` has no effect on the Masin routes (F5 T3 C1, 2026-11-06) — RESOLVED 2026-12-13 (was deferred class B)

- **Found:** Professional 02-08-2026, `other/hypo7` (Masin clay): `-no` moves sigyy -231.8090 -> -231.8126. The GNU Masin kernels integrate with a fixed Runge-Kutta substep count (`MASIN_BASIC_NSUB`), so the switch does nothing there (-231.789 either way). The von Wolffersdorff route matches the Professional (-863.7163 both).
- **Severity:** LOW. **Effort:** unknown (the Professional Masin substepping scheme is not documented). DIVERGENCES HYPO-SUBSTEPPING-MASIN.
- **Resolution (2026-12-13, feature hypo-step-doubling T4):** the Professional integrates every Masin law inside `hypo_law` (decoded from its binary). The GNU now does the same, and `-no` works: `hypo7`/`12`/`13` with `-no` equal to 1e-12. Rows HYPO-SUBSTEPPING-MASIN, C22-HYPO12-DT, MASIN-IGS-STEP (owner "Igual que K14b") and HYHIS1-SUBSTEP closed.

### C112. `materi_plasti_maximum_iterations` default: manual 20000, GNU 1000 (F5 T3 B, 2026-11-06) — RESOLVED 2026-11-06

- **Found:** manual 6.804: "Default at maximum 20000 iterations are allowed". The GNU cap without the record is `MAX_ITER` 1000 (`stress.cc`), 10 for viscoplastic and 2 for nonlocal viscoplastic groups; `MAX_ITER` also bounds the membrane plane-stress loop.
- **Note:** raising the default only changes runs whose plastic loop does not converge within 1000 iterations (the cap is silent), but those runs change output and time.
- **Severity:** LOW. **Effort:** small code (a separate constant for the plastic loop); owner decision (follow the manual or keep 1000).
- **Decision** (owner 2026-11-06: "vamos a 20000. Es un límite que si hay convergencia más rápida no llega a cumplirse y evitarmos cortes antes de convergencia") and **resolution:** `MAX_PLASTI_ITER` 20000 (`stress.cc`) for the plastic loop; the membrane loop keeps `MAX_ITER` 1000. Impact (instrumented corpus, 931 inputs: test-2026, test-2014, Professional test/other, validation, incremental_driver): only sfnet `examp10` and `examp16` pass 1000 iterations, and both reach 20000 (points that do not converge); every other input is unchanged. `examp10` moves 3e-7 in the displacements; `examp16` node 26 sigyy -218129 -> -237309 (Professional -271692; summed |GNU - Professional| over node_dof 3.61e6 -> 3.44e6), run time 1 s -> 3 s. Test `materi_plasti_maximum_iterations_default1` (examp16 copy, node 26 target).

### C111. `post_point_eps_iso` and `post_point_node_type -node` have no effect in the Professional (F5 T2 V9, 2026-11-04) — DECIDED 2026-11-05 (class A)

- **Found:** Professional 02-08-2026, v9t probes on a 3-element quad4 mesh: a post point 0.0015 beyond the mesh is not found with `post_point_eps_iso 0.1`; with `mesh -follow_material` (edge moved 3 -> 3.1) `post_point_node_type -node` gives the `-node_start_refined` result and a point at 3.05 is not found.
- **GNU:** follows the manual (6.957, 6.959): found with 0.1 (velx 0.1000071), `-node` searches the deformed mesh (tests `post_point_search1`, `post_point_node_type1`). DIVERGENCES POST-POINT-SEARCH.
- **Severity:** LOW. **Effort:** small either way; owner decision (follow the manual or the Professional).
- **Decision** (owner 2026-11-05: "manual+GNU, creo que es lo mejor"): the GNU keeps the manual behaviour; deliberate divergence DIVERGENCES POST-POINT-SEARCH (class A).

### C110. `post_node_rhside_fixed` / `_free` are maxima in the GNU, sums in the manual (F5 T2 V9, 2026-11-04) — RESOLVED 2026-11-05

- **Found:** manual 6.948/6.949: "filled with the sum of node_rhside" for the prescribed / free dofs; the Professional 02-08-2026 gives signed sums (v9pro r0: fixed 2.2e-14, free -2.1e-14). The GNU `post_node_rhside_fixed_free()` (`post.cc`) stores the largest absolute value per dof (2.38 / 1.56e-12 on the same input), so `post_node_rhside_ratio` differs too (v9t t3, von Mises, 2 iterations: Professional 12.94 by default and 1.24 with `-post_node_rhside_free`; GNU 11.49 with the method). The manual 6.950 rule "fixed below 1.e-10 -> the free value" is a threshold 1.e-6 with no fallback in the GNU.
- **Note:** the ratio is read by the iteration control (`top.cc`), so a change moves convergence decisions of existing runs.
- **Severity:** LOW. **Effort:** small code, large blast radius (iteration counts); owner decision.
- **Decision** (owner 2026-11-05: "converjamos. Registramos la suma") and **resolution:** `post_node_rhside_fixed_free()` now stores the signed sums per principal dof. The ratio is the measured Professional rule: per principal dof, the mean |node_rhside| over the free nodes divided by the mean over the fixed nodes (the mean free value when the fixed one is below 1.e-10, and always with `-post_node_rhside_free`), the largest over the dofs. `top.cc` re-evaluates it after the post-solve material pass, so the reported records are those of the final residual (this also resolves C63). Professional probes (c110pro, v9t t3 input): fixed -3.98859 0.0908132 / free 3.98859 -0.0908132, ratio 12.9442 (GNU 12.9430) and 1.23884 with the method (GNU 1.23878). Tests `post_node_rhside_ratio1`, `post_node_rhside_ratio_method1`. The iteration control still uses the per-iteration ratio, with the new formula: `control_timestep_iterations_automatic_default1` 843 -> 723 printed iterations (Professional 654), `_minimum_maximum_wished1` 944 -> 968 (Professional 682); final ratio closer to the Professional in both.

### C109. Generic `post_calcul` item names differ from the Professional `post_calcul_label` (F5 T2 V8, 2026-11-04) — RESOLVED 2026-11-25 (= Professional, K12; was class A 2026-11-04)

- **Resolution** (2026-11-25, owner: "cuestiones de nombre, salvo que nos
  fuercen a un cambio grande, que lo comentamos, seguimos a Pro"): the
  generic items are named `<operator>_<unknown>` (`a_ept`, `va0_ept`,
  `ve0x_sig`, `s_sig`, `sd_ept`, `abs_temp`, `n_sig`, `p_sig`) as the
  Professional `.dbs` (probes k12). The print file names follow
  (`a_vel.82`, `a_dis.44`). Together with K12 (`-prival` / `-privec`
  smallest first).

- **Found:** the `.dbs` record `post_calcul_label` (manual 6.904, now written by `print_db.cc`) of the Professional 02-08-2026 names the generic operators with an underscore: `-a_ept -va0_ept -va1_ept -va2_ept -s_ept`. The GNU names have no separator: `-aept -va0ept -va1ept -va2ept -sept`. The pressure, safety and apparent names agree (`-to_pres -st_pres -dy_pres -safety_piping -safety_lifting -young_apparent -poisson_apparent`).
- **Manual:** its example is `-aept` (post_calcul_label names, `target_item` section), so by S2 the GNU keeps its names (DIVERGENCES POST-CALCUL-LABEL-NAMES).
- **Severity:** LOW. **Effort:** small (the name builder in `calcul.cc`, `calculate()`), but renaming changes existing GNU output: vtk / gmsh / node print names and `target_item` labels; owner decision.
- **Decision** (owner 2026-11-04: "mantenemos nombres GNU-manual"): the GNU keeps the manual names; deliberate divergence DIVERGENCES POST-CALCUL-LABEL-NAMES (class A).

### C108. V7 per-model dof labels and total strain kappa measures differ from the Professional (F5 T2 C107 probes, 2026-11-04) — RESOLVED 2026-11-04

- **Correction of V7:** the V7 claim "the Professional accepts the initialisations but adds no dof" is wrong. The probes of `0fa067b` (scratch `v7pro`, kappa_shear_ip_state1 model, von Mises) show that the Professional 02-08-2026 adds every dof except `_camclay`, which it rejects.
  - **Per-model plastic strains:** values equal to GNU (eppvo* = epp* under von Mises, the other models 0; C107 probe on druckprag tria3: identical to 6 digits). Labels differ: Professional `eppvo` / `eppmo` / `eppte` / `eppca` / `eppco` / `eppdi` / `eppdr` / `eppha`, GNU `eppvm` / `eppmc` / `epptn` / `eppcap` / `eppcmp` / `eppdip` / `eppdrp` / `epphs`. The GNU cap yy label is the typo `eppcappyy`.
  - **Total strain kappas:** labels `kapto` / `strtocokap` / `strtoshkap` / `strtotekap` (GNU `eptk` / `eptkc` / `eptks` / `eptkt`) and different values. Node 1: kappa 0.0076321 vs GNU 0.008065; shear 0.007231 vs 0.0080105; compression -0.0100122 (signed) vs GNU +0.0100122; tension 0 vs GNU 0.0040283.
- **Manual:** 4.45-4.48 give no formula ("maximum strain size", "maximum principal compression total strain"), so by S2 the Professional is the oracle for the measures.
- **Docs to rewrite with the fix:** DIVERGENCES STRAIN-PLASTI-MODEL-DOFS, the SEGUIMIENTO V7 row and lines, the V7 user and developer pages.
- **Severity:** LOW. **Effort:** medium (measures to identify; renaming the older labels changes existing GNU output, owner decision).
- **Labels resolved 2026-11-04** (owner: "si, pásalas"): `database.cc` uses the Professional labels for the 8 per-model plastic strains (`eppca`, `eppco`, `eppdi`, `eppdr`, `eppha`, `eppmo`, `eppte`, `eppvo`; the `eppcappyy` typo is gone) and the 4 kappas (`kapto`, `strtocokap`, `strtoshkap`, `strtotekap`). Camclay keeps `eppcc` (the Professional rejects that initialisation). The `mstrain_*` targets were renamed; RED: the old binary rejects `-eppdrxy` ("I do not know").
- **Measures resolved 2026-11-04** (S2): analytic Professional probe on `materi_strain_total_kappa1`. The kappa equals GNU. The compression kappa is now signed (negative, history minimum, `materi.cc`). The Professional's current (non-history) compression / shear values and its zero tension kappa contradict the manual ("as occurred in history"): DIVERGENCES STRAIN-KAPPA-HISTORY. The V7 docs (DIVERGENCES, SEGUIMIENTO, manual pages) were corrected. The remaining non-uniform differences (node 1 kapto 0.0076321 vs 0.008065) come from the total strain itself (ept differs in that von Mises run), not from the kappa measure.

### C107. The older per-model plastic strain dofs ignore the model and the epp recovery (F5 T2 V7, 2026-11-03) — RESOLVED 2026-11-04

- **Found:** `materi_strain_plasti_hardsoil / _cap / _compression / _diprisco / _druckprag` (`ddacc43`, `materi.cc` consolidated block) get the plastic strain increment in every element group, whatever its model.
  - **The Professional:** 02-08-2026, kappa_shear_ip_state1 model (von Mises): `_druckprag`, `_hardsoil` and `_cap` dofs are added and stay 0.
  - **The GNU:** these dofs use the h_lump weight, and `general.cc` lists none of their types in the strain recovery weight list. On tria3 their nodal value differs from epp at shared nodes (node 2: eppdrp -0.00164 vs eppxx -0.00166).
  - **V7 dofs:** the 4 new dofs (camclay / mohr_coul / tension / vonmises) are filled only for the group's model, with the epp recovery.
- **Severity:** LOW. **Effort:** small. Move the 5 dofs to the V7 block. This changes existing output (the `mstrain_*` tests), so it needs an owner decision first.
- **Resolution** (owner 2026-11-04: "sí, implementalo así. Los llevamos a cero si no tienen ese modelo"): the 5 dofs moved to the per-model block of `materi.cc` (model gating with `get_group_data`: hardsoil, cap / cap1, compression / compression_direct, diprisco, druckprag) and to the `general.cc` strain recovery weight list; the old h_lump block was removed. Under another model they stay 0, in their model they equal epp. RED: `materi_strain_plasti_model5` (druckprag on tria3) gave eppcap* = epphs* = 0.913406 with the old binary. The `mstrain_*` and `mhardsoil_*` targets still hold.

### C98. Meaning of `print_vtk_coord` / `control_print_vtk_coord` (F5 W2 V2, 2026-11-02) — RESOLVED 2026-11-02

- **Measured** (Professional 02-08-2026): every vtk file has `POINTS` and a
  point field `VECTORS coord`; `print_vtk_coord -no` or
  `control_print_vtk_coord 0 -no` removes only that field, a control record
  overrules the global one. The GNU has no `coord` field and its `-no`
  (Sprint 11 decision, manual 6.340 "the coordinates of nodes is plotted in
  vtk") omits `POINTS`. The F5 global record keeps the GNU meaning.
  DIVERGENCES `C98` (class B).
- **Severity**: LOW. **Effort**: small (add the field, change the `-no`
  branch; owner decision first: it adds a field to every GNU vtk file and
  changes an existing record).
- **Resolution** (owner 2026-11-02 "dale, seguí a Pro"): `print_vt.cc`
  always writes `POINTS` and adds `VECTORS coord` (stored node coordinates)
  first in `POINT_DATA`; `-no` drops only that field. Tests test-2014
  `vtk_coord1`, test-2026 `print_vtk_coord1/2` updated. DIVERGENCES row
  removed.

### C97. Professional `tutorial_4` does not run in the GNU; its nonlinear result differs (F5 W1 U6, 2026-11-02) — RESOLVED (2026-12-10)

- **Measured** (`test/tutorial/tutorial_4/tutorial_4.dat` with
  `test_calculation true`, the `linear_calculation_apply` example): the GNU
  stops with "post_calcul -materi_stress -force is a NODAL calculation;
  POST_LINE_DOF/POST_POINT_DOF/POST_QUADRILATERAL_DOF records are not
  supported" (the input has `post_point`), and without `-force` with
  "Error detected in gid 6 printing" (`control_print_gid -separate_index`).
  Without both: `post_node_result 0` velx -2.29 GNU, -4.17 Professional
  02-08-2026 (`linear_calculation_apply -no`); with `-yes` the GNU ends at
  `post_node_rhside_ratio` 4.6e-13, the Professional at 3.9e-2.
- **Severity**: LOW. **Effort**: medium (three separate causes: the
  `-force` + `post_point` refusal, the GiD print, the excavation /
  interface / groundflow result).

- **Progress (2026-12-09):** the `-force` + `post_point` refusal is
  resolved: the nodal section forces are interpolated at the point
  (= Professional 02-08-2026 `post_point_dof_calcul`, test
  `msf_post_point1`). The GiD `-separate_index` print no longer stops
  either. With `test_calculation true`, tutorial_4 now runs to the end in
  both programs. Neither one meets the input's own target
  (`post_node_result 0` velx -11.0366): Professional 298.978, GNU 320.275.
  Remaining: the excavation / interface / groundflow result (the full
  run takes over 10 minutes in both programs).
- **2026-12-10:** with `test_calculation true` both runs take seconds
  (Professional 3 s, GNU 13 s), not 10 minutes. The interface generation
  (records 96 / 97, shared nodes) was wrong in the GNU (degenerate
  interfaces) and is now equal to the Professional (C176: mesh after the
  generation identical, 1207 nodes); the result stays GNU 320.217 vs
  Professional 298.978, so the difference comes from the excavation /
  groundflow / plasticity part.
- **Resolved (2026-12-10):** bisection by control index (c97b) showed the
  difference already present before the first step: the geostatic resets
  `control_reset_value_multi_linear 101 / 102` wrote 0 in the GNU.
  `data.cc` called `table_xy` with length 0 (`spatial_nl` = 0 for
  `_multi_linear`), so the table was never read. Now it reads the record
  length and adds the table value like the other distributions. tutorial_4
  (`test_calculation true`): GNU 299.008 vs Professional 298.978 (before
  320.217); final stresses within 0.1 %. The remaining displacement
  difference is split off as C177. Test `control_reset_value_multi_linear1`
  (RED with the previous binary: sigyy -142.515 instead of -152.2).

### C179. Gravity on a `node_mass` acts with the opposite sign (C162 probes, 2026-12-10) — RESOLVED (2026-12-10)

- **Found:** `dof.cc` `parallel_new_dof_before()` adds
  `node_mass * force_gravity` to `tmp` and does `node_rhside -= tmp`, so
  the gravity load of a node mass points up. Professional 02-08-2026,
  model of `post_materi_inertia_summed1` with `node_mass 8 1. 1.` and
  gravity (0, -10) (probe c162 r2): node 5 disy -3.360e-4, without the
  node mass -3.251e-4 (GNU equal there); GNU -3.143e-4, the same shift
  with the opposite sign. With `node_force 5 0. -10.` instead of gravity
  and `node_mass` on nodes 5 and 8 both codes are equal (probe r1).
- **Note:** the GNU `node_inertia` fill `m*(a + g)` of a node mass
  (test-2014 `node_force_inertia`, target -20.11) uses the same term.
- **Severity:** LOW. **Effort:** small code; it changes the output of
  every model with `node_mass` and gravity. DIVERGENCES NODE-MASS-GRAVITY.
- **Resolved (2026-12-10):** three Professional rules, probes c179 s1-s3
  (model of r2 with `node_inertia 8`; s1 inertia applied, s2 without
  `control_inertia_apply`, s3 without the node mass):
  1. the gravity load `m*g` of a node mass is an external force,
     `node_rhside += m*g`;
  2. the node mass inertia `m*a` (matrix `m/dt`) enters only when the
     inertia is applied (`inertia_apply` / `control_inertia_apply -yes`,
     read as in `general.cc`); s2 Professional node 8 vely 0, GNU before
     5.95e-7;
  3. a node mass never fills `node_inertia`: without the inertia applied
     the record keeps its input values (s2: 0, GNU before m*(a+g) =
     -9.99998), with it the material share only (C162).
  s1 / s2 / s3 node 5 and 8 disy and `node_inertia 8` equal to 10 digits.
  Tests `node_mass_gravity1` / `node_mass_gravity2` (new; the previous
  binary gives -3.143e-4 and vely 5.95e-7); test-2014
  `node_force_inertia` retargeted to node 3 veliy -1.550005e-5 =
  Professional (the old target was the removed fill). DIVERGENCES row
  NODE-MASS-GRAVITY removed.

### C185. Classic Mohr-Coulomb loses the triaxial edge (sigma2 = sigma3) and depends on the step count (owner probe, 2026-12-14) — RESOLVED for linear elasticity (2026-12-14); Lade coarse-step residual open (class B MC-EDGE-RETURN)

- **Found**: axisymmetric single quad4, homogeneous symmetric strain
  (eptxx = eptzz 0.002, eptyy -0.004) from -100, E 100000, nu 0.25,
  phi = psi = 30 deg, c 1. Analytic and Professional 02-08-2026 (every step
  count): sigxx = sigzz = -138.8452994612, sigyy -420. GNU 4 steps:
  -138.8492 / -420.0116 / -337.0814; 400 steps -140.3175 for sigzz;
  psi 0, 400 steps -58.99 / -180.45 / -60.56 (Professional -59.31 /
  -181.39 / -59.31).
- **Origin**: not a regression. The classic law did not exist in the GNU
  fork (2016 initial version and every revision before `b315ade`: only
  `group_materi_plasti_mohr_coul_direct`); it was written by this project
  in `b315ade` (2026-08-25), on the generic central-difference flow
  gradient. Built in a scratch copy, `b315ade` gives the same numbers as
  master on the probe without `control_reset` (which that revision does
  not read): dt 0.001 -223.877 / -322.386 / -106.307 both, Professional
  -105.512 / -320 / -105.512.
- **Root cause**: `f = max` over the planes is not differentiable at an
  edge. The central difference of `plasti_rule()` (step 1e-5 |sig|)
  blends the two planes by the round-off difference of the two equal
  stresses (`matrix_eigenvalues` at a double root is only accurate to
  ~sqrt(machine eps) |sig|) and picks one plane outside the step; the
  `stress.cc` driver keeps that direction after the principal order
  flips. Probe: 1.9e-5 after the first plastic step, 0.44 after the
  second, sigzz -337.08 after the third.
- **Resolution**: `stress.cc` `mohr_coul_edge_dir()`: for a trial on an
  edge (two principal stresses equal within the 1e-5 |sig| step of the
  generic gradient), one-plane return of the trial in principal space; if
  the order flips, Koiter's two-plane direction from the 2x2 system
  (elastic stiffness of the return in the principal axes). Faces, trials
  off the edges and the apex keep the generic gradient (MC-RETURN-PRO and
  MC-VERTEX-ZZ guards unchanged). Applying the edge return to every trial
  whose one-plane return crosses an edge broke `mmc_tension_vertex1/2`
  (class A, sigzz 6.81 / 6.54: lagged yy equilibrium, one iteration per
  step), so it is limited to on-edge trials. Commit `7f0c957`. Linear elasticity:
  analytic = Professional for 1 to 4000 steps (to 2e-6), psi 0 the same.
  Tests `mohr_coul_edge_triaxial1/2`; `group_materi_elasti_lade_mohr_coul1`
  retargeted to the Professional value (-131.047913817 both).
- **Residual**: Lade elasticity at coarse steps (1 step -194.89 against
  -185.55, 4 steps -148.50 against -147.90; equal from 40 steps). Class B
  row MC-EDGE-RETURN.
- **Near-edge outer half (2026-12-19, owner decision)**: the edge return
  now applies to every trial whose one-plane return crosses an edge (was:
  only when it overshoots by more than the trial's distance). Sweep of
  the 3D hex8 near-edge test (lateral rates 0 to 0.45, 1 to 16 steps)
  against an independent exact multi-surface integrator: 9 of 49 off
  before (rate 0.25, 1 step, sigzz -348.71 against -152.18), 49 of 49
  exact now; tests `mohr_coul_near_edge_outer1/2`. The class A guards
  `mmc_tension_vertex1/2` need the converged equilibrium: they now set
  `control_timestep_iterations 0 20` (default 2: sigzz 6.81; 20:
  2.7e-4). The Lade coarse-step residual is unchanged.
- **Severity**: HIGH for triaxial-type states (gross, step-dependent
  error). **Effort**: medium.

- Open (verifier, 2026-12-14): `mohr_coul_edge_dir` acts only when the
  trial has two principal stresses equal within 1e-5 |sig|. A trial near
  an edge (any real mesh, or a lateral rate 0.4999 instead of 0.5 in the
  3D hex8 triaxial) keeps the generic central-difference return and still
  drifts: sigxx -220.68 at 4 steps and sigzz -144.75 at 40 steps, against
  the Professional -138.884 / -138.854; rate 0.49, 40 steps: -153.48 vs
  -139.38. Extending the edge return to trials whose return crosses an
  edge broke the class A guards `mmc_tension_vertex1/2` (lagged
  equilibrium leaves an irreversible eppzz). Next step: a closest-point
  return that detects the edge after the one-plane return, restricted so
  the vertex guards hold.
- Near-edge inner zone RESOLVED (2026-12-14): an off-edge trial takes the
  edge return when the one-plane return overshoots the edge by more than
  the trial's distance to it. Rate 0.4999, 4 steps: sigxx = sigzz
  -138.851 (= analytic; was -139.36 / -220.68); rate 0.49, 40 steps:
  -139.379 both (was -139.38 / -153.66). The Professional drifts there
  (-138.851 / -138.884; -139.726 / -139.379): class D MC-NEAR-EDGE-PRO.
  Tests `mohr_coul_near_edge1/2`. The C115 guards move (owner approval
  2026-12-14, element 2 has a near-edge trial, still equal to the run with
  phi and c reduced by hand): `group_materi_plasti_bounda_index1` node 3
  sigxy -0.011713544198 -> -0.00744226066017 (Professional
  -0.0153359252283), `group_materi_plasti_bounda_factor_index1`
  -0.0691047043474 -> -0.0432466014214 (Professional -0.0448719436804).
  Still open: the outer near-edge zone (lateral rate about 0.3) keeps the
  one-plane return; widening the rule breaks `mmc_tension_vertex1/2`.

### C186. `matrix_eigenvalues`: an absolute threshold gives wrong principal stresses for small numbers (2026-12-14) — RESOLVED (2026-12-14)

- **Found**: trace of the unconverged plastic returns of sfnet `examp10`
  (C187). `math.cc` took the reduced cubic invariant q as zero for
  |q| < 1e-10 (code of 2016). q has the units of the stress cubed: uniaxial
  stresses below 1.1e-3 (e.g. GPa) gave 0.911 s, 0.333 s, -0.244 s.
- **Evidence**: one quad4, `group_materi_plasti_tension`, E and strength
  scaled by 1, 1e-2, 1e-3, 1e-4: sigyy / scale GNU 0.5, 0.5, 0.363, 0.363;
  Professional 02-08-2026 0.5 for all.
- **Resolution**: the test is removed; only p = 0 (three equal values) is
  special. Hardsoil keeps its earlier private scaling of the strain (removing
  it only moves round-off). Test
  `group_materi_plasti_tension_small_stress1`.
- **Severity**: MEDIUM (silent, depends on the units). **Effort**: cheap.

### C187. The plastic return can end unconverged without notice; the yield tolerance is absolute (2026-12-14) — RESOLVED (2026-12-14)

- **Found**: nothing checked `plasti_found` after the plastic loop.
  Instrumented corpus (2060 inputs; ten large Professional models stopped at
  150 s): sfnet `examp16`, its copy
  `materi_plasti_maximum_iterations_default1` and `examp10` accepted
  unconverged points, with f up to 17 % of the stress; two more inputs do so
  on purpose (cap 1, a diverging expected error).
- **Cause**: `examp10` C186. `examp16`: `EPS_F` 1e-6 is absolute; with
  stresses of 3e5 Pa the round-off of the principal stresses (~1e-10
  relative) is above it. A converged return was restarted until the 20000
  iterations were used up and the iterate at that moment was kept. Also one
  Mohr-Coulomb element in Pa reached the cap in most steps.
- **Resolution**: tolerance max(1e-6, 1e-9 |sig|) for the laws written in
  principal stresses, and a warning at the end of the run with the number of
  steps, points, last time and element. `examp16`: 2 steps with one point
  each remain (93 point updates before), less than half the run time.
- **Corpus** (2050 inputs, master against the fix): only `examp10`, `examp16`,
  `materi_plasti_maximum_iterations_default1` and the diverging
  `nonlocal_name_other_law_error1` change by more than 1e-6.
- **Tests**: `plasti_tolerance_relative1` (new);
  `materi_plasti_maximum_iterations_default1` now checks the cap in the
  warning (owner approval 2026-12-14) instead of node 26 sigyy -237309, an
  unconverged value (-201625 now).
- **Verifier (2026-12-14)**: two defects of the first version corrected.
  (1) The incremental laws were reported as unconverged although they do not
  use the loop. (2) In a group with several laws the tolerance of the law with
  the largest f also covered laws whose f is not a stress: hardsoil with
  compression in Pa, sigxx -1975529 instead of -1944948. Each law is now
  checked with its own tolerance. Tests `plasti_cap_warning_incremental1`,
  `plasti_tolerance_multi_law1`.
- **Not changed**: the absolute floor 1e-6 also dominates for strengths close
  to 1e-6; the Professional gives the same values there.
- **Known limit**: `matsuokanakai` (f is the stress cubed) keeps the absolute
  tolerance and in Pa often reaches the cap; the stresses are usually right
  (3e-8) and the run now warns.
- **Open**: node 26 of that foundation is -271692 in the Professional; not
  explained. The membrane loop has no report at its cap.
- **Severity**: MEDIUM. **Effort**: medium.

### C199. Hardening-softening Mohr-Coulomb had no edge or apex return (2026-12-16) — RESOLVED (2026-12-16)

- **Found**: documented limit of C188, measured at the owner's request. One
  hex8, 8 strain paths, 1 / 10 / 100 steps, against an independent implicit
  Koiter return.
- **Symptom**: on the faces both programs are exact. At the apex the GNU was
  arbitrary (isotropic tension with hardening, 1 step: -84.8 / -35.3 / -84.8
  for 0.323) and off by up to 0.11 exactly on an edge. The Professional is
  exact on an edge, but wrong and step dependent near an edge (up to 2.8) and
  at the apex (up to 0.4). More steps do not converge to the answer at the apex.
- **Owner decision**: the analytic answer is the target, not the Professional.
- **Fix**: `mohr_coul_edge_dir()` (`stress.cc`) also serves this law, with the
  parameters of `mohr_coul_hs_data()` (`plasti.cc`, shared with the yield rule)
  at the `kapsh` that is frozen during the return.
- **Verification**: tests `mohr_coul_hs_apex1/2`, `mohr_coul_hs_edge1`,
  `mohr_coul_hs_near_edge_direct1`, RED before. Suite 1918 OK / 0 failures.
  Independent verifier: no blockers; 106 random cases at 60 iterations with
  error at most 2e-5 (85 of them above 1e-3 before), equal `_0` / `_1`
  parameters = the classic law, classic law unchanged.
- **Residual**: the outer half of the edge zone (MC-EDGE-RETURN); three
  verifier cases there became worse (relative error 0.08 to 0.20, 0.04 to 0.06,
  and 0.24 to 0.38 with 2 iterations). Two further limits shared with the
  classic law: C200 and C201.
- **Severity**: HIGH. **Effort**: small.

### C200. Mohr-Coulomb with `group_materi_plasti_tension` can end off the surface (C199 verifier, 2026-12-16) — RESOLVED (2026-12-17)

- **Cause**: the tension law, also without Mohr-Coulomb. At its corners (two
  or three principal stresses at the limit, or the limit plus a Mohr-Coulomb
  plane) the return to one plane at a time overshoots, and for nearly equal
  principal stresses the round-off selected the sequence. Integration points
  with equal strain got different stresses; each was admissible, but the node
  stress extrapolated from them could leave the surface.
- **Fix**: `multi_surface_dir()` (`stress.cc`) returns to all the active
  planes at once. The analytic result is the target; the Professional
  02-08-2026 overshoots too (class D, TENSION-CORNER).
- **Result** (400 random paths, both laws): node stress outside a surface 19
  before, 0 now; error above 1e-3 c 258 before, 30 now. The 30 pass through a
  stage with two Mohr-Coulomb planes (outer half of the edge zone, the known
  limit of C188 / C199).
- **Tests**: `tension_corner_biaxial1`, `tension_corner_mohr_coul1/2/3`,
  `tension_corner_mohr_coul_hs1` (fail before); `tension_corner_scale1`,
  `tension_corner_visco_name1`, `tension_corner_lade1` (verifier findings on
  the first version of the fix).
- **Limits**: linear elasticity only; with Lade, hyperelasticity,
  compressibility, kinematic hardening, membranes or viscosity by name the
  update from before C200 is kept.
- **Changed target**: `group_materi_plasti_tension_small_stress1` (C186) had
  the Professional value sigxx 3.33e-5; now the analytic 5e-5.

Original report:

- **Symptom**: random one-element 2D paths that combine the tension law with
  Mohr-Coulomb near the compression edge: 2 of 36 end outside the
  Mohr-Coulomb surface (by 1.9 c and 0.37 c) without a warning.
- **Extent**: the classic law does it too, before and after C199. The
  hardening-softening law did not violate the surface there before C199, but
  its lateral stresses were wrong (unequal for equal lateral strains).
- **Next step**: the return works on one law at a time; trace how it switches
  between the two laws at the edge. Compare with the Professional.
- **Severity**: MEDIUM (silent). **Effort**: unknown.

### C201. Apex return can reach the iteration cap with a correct stress (C199 verifier, 2026-12-16) — RESOLVED (2026-12-17, with C200)

- **Cause**: `matrix_eigenvalues()` is off by about 1e-7 of the stress when two
  principal stresses are equal, above the yield tolerance of 1e-9.
- **Fix**: `yield_principal_stresses()` (`plasti.cc`), Jacobi near equal values,
  for the Mohr-Coulomb and tension laws. The 5 Mohr-Coulomb cases of the C199
  verifier no longer warn. Cases with Drucker-Prager and Mohr-Coulomb in one
  group still reached the cap: not this defect, see C204.

Original report:

- **Symptom**: some apex returns run to the 20000-iteration cap and print the
  "can be off the yield surface" warning, although the stress is right to
  4e-8. Classic law (since C188) and hardening-softening law (C199).
- **Next step**: stop criterion of the cutting-plane driver at the apex,
  where f is at the round-off level.
- **Severity**: LOW (false warning, run time). **Effort**: small.

### C204. Drucker-Prager has no return to its tensile apex (study of the C201 note, 2026-12-17) — RESOLVED (2026-12-17)

- **Symptom**: `group_materi_plasti_druckprag`, alone or with Mohr-Coulomb, in
  extension beyond the apex: iteration cap with a wrong stress, or a
  compressive stress without a warning (uniform extension 2e-3, 10 steps:
  -3.08 / -3.08 / -10.79 instead of 1.098). 52 of 83 random paths that reach
  the apex were off by more than 1 % of c, 6 of them without a warning.
- **Cause**: the fixed-direction return passes `sig_eq = 0` before `f = 0`.
- **Fix**: `druckprag_apex_dir()` (`stress.cc`), direction `D^-1 (sig - apex)`.
  The 83 paths are now exact (1e-10 c). The Professional 02-08-2026 is off
  for unequal strains (class D, DRUCKPRAG-APEX).
- **Left out**: Lade elasticity. Hyperelasticity is approximate at the apex
  (before: no result within 120 s in 5 of 6 probes).

### C205. Corner between Drucker-Prager and Mohr-Coulomb overshoots (2026-12-17) — RESOLVED (2026-12-17)

- **Symptom**: the cone and a second law (Mohr-Coulomb, or the tension law)
  active together: admissible stress off the analytic corner, dependent on the
  steps, without a warning.
- **Fix**: `multi_surface_dir()` (`stress.cc`, was `tension_corner_dir()`) has
  the cone as a nonlinear surface, `cone_corner_return()` (Newton), with a
  search along the intersection when Newton fails, `cone_corner_starts()`. The
  Professional 02-08-2026 overshoots (class D, DRUCKPRAG-CORNER).
- **Left out**: Lade elasticity; the options `_tensionlimit` and
  `_tensioncutoff`.
- **Cost**: usually none; 3 to 6 times slower when every point is at the apex
  of the cone in a group with a second law (worst case 0.7 s to 4.1 s).

### C209. `db()` GET into caller buffers without a capacity: fixed record lengths and buffer constants (C138 discussion, 2026-12-19) — RESOLVED 2026-12-22 (feature C209)

- **Found**: C138 raised the `post_calcul` pair limit by resizing records and
  buffers (`MCALCUL_PAIRS`). The limit lives in three layers: the dense
  record slots (`data_length` per record and index, `db_allocate()`); the
  `db()` GET interface, which copies into a caller pointer without a
  capacity (contract: the buffer holds `data_length` values,
  `db_buffer_contract.md`, `scripts/audit_db_buffers.py`); and the fixed
  caller buffers (`calcul[2*MCALCUL_PAIRS]`, `ncalc[MCALCUL]`,
  `DATA_ITEM_SIZE` arrays). A short buffer is a latent overflow (the `-O2`
  class of bugs).
- **Proposal (owner, 2026-12-19)**: a vector accessor, for example
  `std::vector<long> db_get_int( record, index, version )` /
  `db_get_dbl(...)`, that also returns the `db_long` overflow (C129). Migrate
  incrementally, module by module, first the visible limits (`post_calcul`,
  `post_node`, the prints). Buffer constants (`MCALCUL`, `MCALCUL_START`,
  `DATA_ITEM_SIZE` as a buffer size) then become input validation only
  (a limit equal to the Professional, or none: class C extension).
- **Keep**: the dense storage of nodal records (`NODE_DOF_CALCUL` per node);
  growth stays with `db_data_length_increase()`. A vector per node would cost
  one allocation per node.
- **Size**: about 2600 `db()` and 1600 `array_*` calls; no single refactor.
- **Severity**: LOW (no wrong result known; audit at 0). **Effort**: large,
  incremental.
- **Resolved** by the feature `odd/tasks/c209-modernization.md` (closed
  2026-12-22, every slice merged into master, outputs byte-identical to
  the baseline except the bugs fixed on the way): typed `db_get` / `db_put`
  / `db_get_vec` access (T2) and the migration of every module (T3, T4);
  dynamic `post_calcul`, `MCALCUL` and `MRANGE` buffers with the limits
  and messages kept (T3, T5); `get_group_data` step values frozen per
  assembly (T6); `print_gid_6` in one pass (T15); `get_new<T>`,
  `array_set` / `array_move` templates and RAII work arrays (T8); shared
  `pri` templates (T9); a hash index for `db_number` (T10); the buffer
  style rule (`buffer_style.md`, T12) applied in cold code (T13) and the
  `MSTRING` define storage (T14). Discarded: per-element allocations (T7,
  below 1 %) and a table / X-macro `db_initialize()` (T11, owner
  2026-12-22: it runs once per run, the per-record comments would be
  lost). Hot fixed buffers (`DATA_ITEM_SIZE`, `MTENDON`, ...) stay by the
  `buffer_style.md` rule. Bugs found and fixed on the way: C213 to C219.


### C210. Hardsoil hardening flow with an intermediate principal stress in 3D (HSHIS-SHARED-NODE close, 2026-12-19) — CLOSED (class A, 2026-12-20)

- **Found** while closing HSHIS-SHARED-NODE (the hardsoil plastic strain
  `materi_strain_plasti_hardsoil` is now restored as an integration-point
  state in `elem.cc`; the shared node is the mean, as the Professional, in
  2D and 3D, test `hardsoil_epp_shared_node1`).
- **Probe**: two hardsoil hex8 (x 0..2, y 0..1, z 0..1), faces z = 0 and
  z = 1 fixed in z, sigxx -100 on x = 2, vely prescribed on top
  (the `hardsoil_epp_shared_node1` loading in 3D), m = 0. Uniform state.
- **Difference**: sigxx and sigyy equal within 1e-4; sigzz GNU -189.687,
  Professional -191.791 (1.1 %); hshis 219.590 / 220.321 (0.3 %);
  epphazz GNU 3.5e-6, Professional 7.3e-5. The GNU hardening flow stays
  in the major/minor principal plane, the Professional has a small
  component along the intermediate stress. Pre-existing (master 92e1763
  gives the same GNU values). In the axisymmetric tests sigxx = sigzz and
  both programs agree; `hardsoil_true_triaxial1` (failure, Rowe) agrees.
- **Closed 2026-12-20** (owner: class A): the difference is made only
  near the q = 0 vertex (isotropic or nearly tied start), where the flow
  is undefined; after the stresses separate both programs give equal
  increments. A strictly ordered start off the surface differs the other
  way (Professional epphazz 0, GNU -2.9e-4). The Professional rule could
  not be identified; the GNU keeps the symmetric `EPS_HS_EDGE` tie
  (DIVERGENCES class A C210-HARDSOIL-INTERMEDIATE).

### C214. 2D geometry tests read a stale third coordinate (C209 T5, 2026-12-21) — RESOLVED (2026-12-21)

- **Found** by the C209 T5 baseline: `creset_geom` (test-2014) failed its
  target after `data()` lost its `MCALCUL` buffer, with identical inputs.
  `geometry()` (`geometry.cc`) reads `ndim` coordinates of the node into
  `coord[MDIM]` but the `geometry_brick` test (and the projection loop)
  run over `MDIM`: in 2D `coord[2]` was whatever the stack held, so a node
  was in or out of a brick depending on earlier calls (the brick of
  `creset_geom` has z centre 0, size 3: inside only while the stale value
  was small).
- **Fixed**: `coord` is set to 0 before it is filled; in 2D the unused
  z coordinate is 0. `creset_geom` passes again; baseline identical on
  every other input.
- **Lesson**: a change that only moves stack usage can expose an
  uninitialised read elsewhere; ASan does not report it (no invalid
  address) and it vanished at `-O1`.

### C227. Remaining global state after the C++ port (T8 review, 2026-12-23) — OPEN

- **Found by**: T8 final report review (owner question "¿por qué sigue habiendo variables globales?").
- **State after wave 8**: `tochnog.h` keeps 9 `extern thread_local` per-worker scratch variables (stress
  recovery flags and weights, HRZ lumping, the current integration-point stress, the switch diagnostic
  stack), classified "per-thread scratch" by the P3 plan. They are one copy per thread, not shared state,
  but they still bypass `tn::RunContext`. Two more cross-file globals remain outside `tochnog.h`:
  `step_first_of_control` (`top.cc`, read by `hypoplas.cc`) and `delete_capture_iteration` (`elem.cc`,
  read and cleared by `so.cc`). The function-static warning flags in `so.cc` are listed in
  `p3_database_plan.md`.
- **Proposed fix**: move the per-thread scratch into `tn::WorkerState` per worker slot, and the two
  cross-file globals into `tn::SerialState`. Keep the byte-identical gate.
- **Severity / effort**: LOW / medium.

### C226. Parser modernization: the `char[]` token buffers of `input.cc` (T8 review, 2026-12-23) — OPEN

- **Found by**: T8 final report review (owner question "¿por qué quedan llamadas a strcpy/strcat/sprintf?").
- **State**: 25 production `strcpy` / `strcat` calls remain after P5 (inventory in
  `ProjectDocs/manual-developer/string_building.md`). 18 are in the `input.cc` parser: the token
  buffers `str`, `str_tmp` and `str_total`, the `define` / `arithmetic` word tables, and the Abaqus element
  type. The other 7 are name tables and the switch stack (`initia.cc`, `miscel.cc`, `database.cc`) and
  `string_reverse` (`math.cc`). None of them builds output text.
- **Proposed fix**: a dedicated parser unit. Make the tokenizer return `std::string` tokens, turn the word
  tables into `std::vector<std::string>`, and migrate the name tables with their readers. Pin it with the
  suite and corpus inputs, which exercise every keyword, `define`, arithmetic and the Abaqus reader. Keep the
  byte-identical gate and the same error messages for bad input.
- **Severity / effort**: LOW / large (the parser is the input surface of every model).

### C225. `make asan` overwrites the caller's `ASAN_OPTIONS` (wave 7 team C tester, 2026-12-23) — OPEN

- **Found by**: wave 7 team C tester round 1 (M16 build-page check).
- **Symptom**: the `asan` target at `makefile:261-266` sets `ASAN_OPTIONS`
  itself, so the caps that AGENTS.md requires (`hard_rss_limit_mb=4000`,
  `detect_leaks=0`, `allocator_may_return_null=1`) are lost when the caller
  passes them.
- **Proposed fix**: append to the caller's value instead of replacing it, or
  default only when unset.
- **Severity / effort**: LOW / cheap.

### C224. Host contract of the caller data lock in embedded runs (wave 6 team A tester, F7) — OPEN, revisit in M19

- **Found by**: wave 6 team A tester round 2 (finding F7), accepted as a host
  contract.
- **Symptom**: `tn::run_main` leaves the owner-aware caller data lock
  (`release_caller_data_lock`, `run_context.h`) to the host's thread
  discipline; a host that calls into the database from another thread during a
  run is not protected.
- **Proposed fix**: decide the embedded host API in M19 (document or enforce).
- **Severity / effort**: LOW / medium.

### C223. `element_volume_set()` 2D area still reads the run context through `triangle_area()` (wave 7 team A tester, 2026-12-23) — OPEN

- **Found by**: wave 7 team A tester round 1 (P3.9 narrow parameters).
- **Symptom**: the 2D branch of `element_volume_set()` takes the dimension
  from the context via `triangle_area()` in `math.cc`, a file owned by team B
  in wave 7, so P3.9 could not narrow it. Documented in
  `ProjectDocs/manual-developer/narrow_parameters.md` and pinned by
  `tests/unit/p3_narrow_params_test.cc`.
- **Proposed fix**: pass the dimension explicitly to `triangle_area()` in a
  wave where `math.cc` is free.
- **Severity / effort**: LOW / cheap.

### C222. `mesh -follow_material`: GNU and Professional differ from the first step (Professional `cylinder_buckle`, B7 probe, 2026-12-22) — CLOSED 2026-12-22 (= deliberate divergence F3-INSTEP, class A)

- **Found by**: B7 (Professional `test/other/cylinder_buckle.dat`: 3D hollow
  cylinder, von Mises, `-updated`, thermal expansion, temperature ramp on the
  inner face, convection on the outer face, `mesh -follow_material` in the
  three directions).
- **Symptom**: GNU master `a0741a31` vs Professional 02-08-2026, node 1010:

  | variant | quantity | GNU | Professional |
  |---|---|---|---|
  | mesh fixed in space (`mesh` line removed) | velx / temperature | 0.00881892 / 1879.8535 | 0.00881892 / 1879.8535 |
  | `follow_material`, first step (t = 0.1) | temperature | 187.877 | 187.985 (0.06 %) |
  | `follow_material`, first step | velx | 0.022039 | 0.021854 (0.8 %) |
  | `follow_material`, t = 1 (the file) | velx | 0.011690 | 0.011792 (0.9 %) |
  | sfnet `ho_mech4` + `materi_strain_plasti` + `follow_material` | post_point 1 kap | 0.066233 | 0.066594 (0.5 %) |

  The Professional's target `0.0118 ±1e-4` is met by the Professional and
  missed by the GNU.
- **Lead**: identical on a fixed mesh, different from the first step with
  `follow_material`, also in the temperature: the geometry the step is
  evaluated on (start, end or current iterate of the step) or the mesh update
  order (mechanics / condif) differs; not the plasticity.
- **Probes**: `.ai/b7` (`cylinder_buckle.dat`, `cbfix.dat`, `cb1.dat`,
  `h4fm.dat`; not committed).
- **Severity**: **LOW**. **Effort**: medium (investigate).
- **Cause**: the known class A divergence F3-INSTEP (owner 2026-10-08,
  re-measured 2026-11-28 in C39-UPD2): with `mesh -follow_material` the GNU
  builds the step on the end-of-step geometry (`locate()` in every
  equilibrium iteration, `top.cc`), the Professional on the start-of-step
  geometry. Timestep study at t = 1, node 1010 velx GNU / Professional:
  dt 0.1 0.011690 / 0.011792 (0.87 %), dt 0.05 0.012241 / 0.012259
  (0.15 %), dt 0.025 0.013434 / 0.013444 (0.08 %); temperature
  1865.21 / 1867.01, 1862.87 / 1863.94, 1862.65 / 1863.10: both converge to
  the same limit. Probes `.ai/c222` (not committed).
- **Decision** (owner, 2026-12-22): "si" (close as covered by F3-INSTEP; the
  measurement added to that DIVERGENCES row). No code change.

### C221. sfnet `examp14`: `slide_geometry` without `slide_stiffness` is a rigid wall in the GNU and inert in the Professional (B2 probe, 2026-12-22) — RESOLVED 2026-12-22

- **Found** re-measuring B2 (`examp14`, Eulerian extrusion through a die:
  fixed mesh, `slide_geometry` on the oblique edge, von Mises with kap
  hardening, `-updated` memory, 4 global h-refinements, 250 steps). The
  Professional 02-08-2026 runs it in its dialect (`bounda_dof`, `mesh`,
  `-size_dev`, a base `group_materi_plasti_vonmises 0 24.3` before the
  `dependency_item`). Post point (2, 0.5), sizedev: Professional 53.19 at
  step 1, then 16.778 constant from t ~ 0.5 to 5; GNU 0.62 growing to
  34.67. `convection_apply -yes` changes neither.
- **Reduced** (`.ai/c221` probes, no refinement, 5 steps):
  - elastic, with or without the slide, with or without the start
    velocity: Professional = rigid translation (velx 1, zero stress); GNU
    with the slide: the material follows the oblique edge (vely -0.052 at
    (0.5, 0.5)) and the stresses grow every step, without the slide zero.
  - von Mises without the slide: GNU zero (rigid translation); the
    Professional deforms in step 1 (sigxx 21.2 at (2, 0.5), velx 0.797 at
    (0.5, 0.5)) and returns to a rigid translation, keeping a residual
    sigyy 1.93; the same with the slide and without the start velocity.
- **Cause**: `slide.cc` keeps the legacy GNU penalty law for a
  `slide_geometry` without `slide_stiffness` (normal velocity constraint,
  `slide_penalty` default 1e15, a GNU-only record): a rigid die wall. The
  Professional manual (6.1042, 6.1047) describes `slide_geometry` as slide
  friction forces with the normal stiffness of `slide_stiffness`; without
  it the Professional applies no constraint. The GNU stress growth at the
  outflow is the integration-point state staying in place on the fixed
  mesh (with `convection_intpnt_apply -yes`, GNU extension C73: 22.9,
  nearly steady).
- **Second difference** (Professional-suspect): the Professional step-1
  deformation of a von Mises model under a rigid translation (GNU: zero).
- **Third difference, a GNU defect**: with `slide_stiffness 1 kn 0.`
  (the Professional frictionless wall) the GNU springs were inert on this
  model: `slide_spring()` acts on the `dis` or `veli` dofs and returned
  without them. The Professional springs act on the displacement
  accumulated over the steps (kn 1e2-1e5, dt 0.02 / 0.2: dt-independent
  velocities, stresses growing linearly with the steps).
- **Decision** (owner, 2026-12-22): "pero lo correcto es más lo de GNU
  que lo de pro, me parece, ¿no? supón una pared de hielo o de teflón,
  sin rozamiento; Pro no permite modelarla. Eso en cuanto a
  slide_geometry. Introducir una fricción es interesante, pero como
  mecanismo secundario a la extrusión", then "si, corregí
  slide_stiffness y mantené la pared rígida." (The Professional can
  model the frictionless wall with `slide_stiffness kn 0.`; it does not
  assume it by default.)
- **Resolution**: the rigid wall stays (DIVERGENCES class C
  SLIDE-GEOMETRY-RIGID-WALL, test `slide_geometry_rigid_wall1`); the
  springs without displacement dofs act on `node_slide_displacement` =
  previous value + v*dt (`slide.cc` `slide_spring()`), test
  `slide_stiffness_fixed_mesh1` = Professional. The step-1 yield of the
  Professional under a rigid translation is class D
  C221-RIGID-TRANSLATION-YIELD (no owner decision recorded).
  `examp14` itself (no `slide_stiffness`) is unchanged, so B2 keeps its
  unreachable target.
- **Severity**: LOW (legacy input; models with `slide_stiffness` = the
  Professional, `slide1`). **Effort**: cheap once decided.

### C220. `post_node -moment` of the Professional is not the manual's moment around the origin (C213 probe, 2026-12-21) — OPEN

- **Found** while fixing C213 (unit quad4, left edge fixed, right edge
  vely -0.01, `bounda_dof`, no `materi_displacement`). The Professional
  02-08-2026 stops on `-moment` with a line, `-all` or a range: "Error,
  a -MOMENT in post_node can only be used i.c.w. -GEOMETRY_CIRCLE or
  -GEOMETRY_POINT." With circles through the nodes (tolerance 1e-4) it
  gives one value: four nodes, centre (0.5, 0.5): 2.291666666668; nodes
  2 and 4, centre (1.5, 0.5): 1.145833333334. Nodal forces (GNU =
  Professional): node 1 (-2.29167, -1.14583), node 2 (0, 1.14583),
  node 3 (2.29167, -1.14583), node 4 (0, 1.14583).
- **GNU**: moment around the origin as the manual says (sum of x Fy -
  y Fx): 0 for the four nodes (equilibrium), 2.29167 for nodes 2 and 4.
- **Reading of the Professional values** (not confirmed): moment around
  the circle centre with the absolute value of each nodal moment (four
  nodes: 4 x 0.5729; two nodes: 2 x 0.5729).
- **Decision** (owner, 2026-12-21): "en principio sí. Creo que lo ideal sería calcular el momento respecto a un punto o nodo dado, pero eso cambiaría la sintaxis. En todo caso, si calculamos el momento respecto al origen y tenemos la resultante, podemos calcular el momento en cualquier otro punto".
  The GNU keeps the manual's moment around the origin for any node set;
  class D row C220-POST-NODE-MOMENT (the Professional contradicts its
  manual). The moment around a point P follows from the origin moment
  and the resultant R of the same nodes (`-node_rhside -sum`):
  M_P = M_O - (x_P R_y - y_P R_x) (3D: M_P = M_O - r_P x R).
- **Not done**: a moment around a given point or node (new syntax);
  revisit only if a model needs it.

### C213. `post_node -node_rhside -moment` reads before the record (C209 T3 verifier, 2026-12-21) — RESOLVED 2026-12-21

- **Found** by the independent verifier of C209 T3: in the `-moment`
  branch of `post.cc` `parallel_post_node()` the `node_rhside` record (one
  value per unknown, `npuknwn`) is indexed with node-dof offsets
  `vel_indx+k*nder`. Without `materi_velocity`, `vel_indx` is -1 and the
  branch reads `work[-1]`: ASan reports a heap-buffer-overflow on a 2D
  condif input (before C209 T3 the same read went to a stack array).
- **Present at** `a9a14ab` (before C209 T3); output `0 0 -0.5` in both
  builds; no suite test covers `post_node ... -moment`.
- **Resolved** (2026-12-21): node_rhside holds one value per principal
  unknown, so `parallel_post_node()` now reads the force components at
  `vel_indx/nder` (as `area.cc`); before, with derivatives the right
  edge moment of a unit quad4 was -1.8e-14 instead of 2.29167. Without
  `materi_velocity` `post()` stops with "Error: post_node -node_rhside
  -moment needs materi_velocity." (before: garbage such as -1.8e-322).
  Tests `post_node_moment_derivatives1`,
  `post_node_moment_no_velocity_error1`. The Professional differs on
  the meaning of the moment itself: C220.

### C212. No material convection in the first step of a run (C163-NODE-MESH-MIXED triage, 2026-12-20) — CLOSED (2026-12-20, class D)

- **Found** while closing C163-NODE-MESH-MIXED: 1D condif bar
  (`node_convection_apply1` without the records, velx 0.1, fixed mesh).
  One step of dt 1: Professional 02-08-2026 temp 0.75 / 0.5 / 0.25 at
  nodes 2 / 3 / 4 (pure diffusion), GNU 0.786191 / 0.549875 / 0.288685
  (with convection). From the second step both give 0.786191 / 0.549875 /
  0.288685. A first tiny step (1e-6) that loads the velocity does not
  change it: the Professional still has no convection in the next step.
- **Impact**: transient only; quasi-steady cases agree after a step.
- **Closed** (2026-12-20, owner: "si, clase D"): the Professional skips
  convection in the first step of a run and in a step that follows a
  step below about 1e-2 to 1e-3 of it (1e-3 then 1: none; 1e-2 then 1
  and 1e-3 then 1e-2: convects); otherwise it convects with exactly v.
  Without inertia each step is the steady problem, whose analytic
  solution 0.78617 at x = 1 the GNU gives from the first step. No code
  change; DIVERGENCES class D row C212-FIRST-STEP-CONVECTION.

### C211. Nodal `hshis` at a shared node after `control_restart` (HSHIS-SHARED-NODE verifier, 2026-12-19) — RESOLVED (2026-12-20)

- **Found** by the independent verifier of HSHIS-SHARED-NODE (`db64da6`):
  `hardsoil_epp_shared_node1` with `control_timestep 10`, `control_restart
  20 -yes`, `control_timestep 30`. The hardsoil integration-point state is
  the same as without the restart (node 1 hshis 388.748 both), but the
  nodal `hshis` at the shared node is 22.0 above the mean of the adjacent
  elements (216.39 against 194.37). The Professional gives the exact mean.
- **Pre-existing**: the baseline 75f0460 has the same offset (210.49
  against 188.47). Restart clears `ELEMENT_DOF_INITIALISED` and rebuilds
  from the nodes; the nodal recovery of `hshis` after that is the suspect.
- **Resolved 2026-12-20**: any `control_restart` (even before the first
  step) clears `ELEMENT_DOF_INITIALISED`; in the rebuilt branch `elem.cc`
  interpolated the NEW hshis from the nodes, where the shared node already
  held the hardsoil element's increment of the same step, and the elastic
  element (whose law never updates hshis) assembled it as its own
  increment. `elem.cc` now starts hshis at the step-start value there too.
  The restarted run equals the run from the start (node 1 388.7475, shared
  node 194.3738 = mean); test `hardsoil_restart_shared_node1` (RED on
  master: 216.39). Not the reset value -100 (a reset of -200 or a shorter
  first stage gave the same offset). Both programs restart exactly as a
  run from the start; the remaining 10 % between them from a zero stress
  start is class D HARDSOIL-TENSION.
### C208. Hardsoil hardening with Eur != E50 stiffer in the Professional (E50/Eur study, 2026-12-18) — RESOLVED (2026-12-19)

- **Found**: one axisymmetric hardsoil element in triaxial compression,
  m 0, Eur = 3 E50 (stiffness independent of the stress, the E50/Eur
  switch never takes Eur). q at axial strain 0.001: GNU 24.16,
  Professional 02-08-2026 26.83; at 0.04: 260.81 against 262.03. The GNU
  follows its analytic form q/E50 + q/(2 E50 (1 - q/qa)) - q/Eur within
  2 %. With Eur = E50 both programs give the analytic hyperbola.
- **Open**: the cause (dilatancy psi, the mapping of the hardening
  parameter gammap to the axial plastic strain, or the elastic part used
  in the yield function f = q/E50 - (1 - q/qa)(2q/Eur + gammap),
  plasti.cc).
- **2026-12-19 (after C207)**: still open with the Mohr-Coulomb cap and
  Rowe dilatancy; C207 verifier probes with Eur = 3 E50 differ from the
  Professional by 0.66 % before failure (sigyy -245.27 / -246.90) and by
  1.3 % with psi 0.8 at 2 % strain (-364.87 / -369.79), while Eur = E50
  agrees to 1e-5. The dilatancy is therefore not the cause.
- **Cause** (probes 2026-12-19): not the law. One element, m 0, E50
  30000, Eur 90000, axial strain 0.001 with 5 / 20 / 50 / 200 / 1000
  steps: GNU q 24.04 / 24.00 / 24.68 / 24.27 / 24.97, Professional
  29.98 / 26.35 / 25.48 / 25.42 / 28.06; neither converges with the step
  size. The effective elastic modulus (q over the elastic axial strain)
  is 30000 to 30330 in the GNU and 31000 to 39800 in the Professional:
  both take Eur in loading steps. In the GNU (instrumented scratch
  build) the E50/Eur decision compared the pressure estimated from each
  Newton iterate with the history; on the virgin path a non-converged
  iterate dipped below it (632 of 12000 evaluations took Eur with 1000
  steps, some in the last iteration). The history itself was raised to
  the iterate estimate and could overshoot the converged pressure, and
  the converged pressure of a plastic loading step scatters below the
  history by the equilibrium tolerance (up to 5e-4 relative).
- **Fix** (owner: "hagas determinista el criterio GNU"): `stress.cc`
  Eur when `|p_est| < hshis (1 - 1e-3)`, or when the step-start
  `|p_start| < hshis (1 - 1e-3)` and `|p_est| < hshis (1 - 1e-10)`
  (band `EPS_HS_INSIDE`); `hshis` = `max(old, |p|)` of the returned
  stress at the end of `set_stress()`. A band on the step-start pressure
  alone delayed the first unloading step (`mhardsoil_unload` failed).
  Verifier blocker (dilatancy): the estimate uses the total strain
  increment, so with psi 0.2 - 0.3 it fell in loading and Eur was taken
  (psi 0.3, 200 steps: q 237.52 against 231.86 converged); Eur on the
  virgin path now also needs the pressure of the previous global
  iteration below the band (psi 0.3: 230.29 / 231.48 / 231.86 for 50 /
  200 / 2000 steps; test `hardsoil_eur_switch_dilatancy1`). Limitation:
  with small steps an unloading keeps E50 until |p| has dropped 1e-3
  below the history (dq 44.34 instead of 45.00 with dt 1e-6).
  New test `hardsoil_eur_switch_loading1` (1000 steps, sigyy -124.756
  analytic), RED on master (-124.97). Result: q 24.04 / 23.89 / 24.67 /
  24.749 for 5 / 20 / 200 / 1000 steps (the coarse-step error is the
  step-start hardening of C157). The Professional stays step-size
  dependent: class D row HARDSOIL-EUR-SWITCH-NOISE.
- **Severity**: LOW (8 % at small strain, 0.5 % near failure).
  **Effort**: medium (probe first).

### C207. Hardsoil stresses differ with non-uniform stress (HSHIS-NON-HARDSOIL probe, 2026-12-18) — RESOLVED (2026-12-19)

- **Found**: two quad4 in axisymmetric triaxial compression (the
  `hardsoil_stress_pressure_history_both1` loading, outer edge at x 2),
  element 1 medium hardsoil, element 2 linear elastic (E 40000, nu 0.3).
  With Eur = E50 and nuur = nu50 (hshis cannot act) node 1 sigyy: GNU
  -802.69, Professional 02-08-2026 -1054.07 (p 419.43 / 547.95). The same
  model with two linear elastic groups agrees exactly, and one hardsoil
  element alone agrees to 0.1 % (C171).
- **Cause** (probes 2026-12-19): (1) most of it is the stiffness base,
  sig1 in the Professional against sig3 in the manual and the GNU (class D
  HARDSOIL-STIFF-BASE, owner kept sig3): with m 0 the gap drops from 31 %
  to 6 %. (2) The rest: the Professional hardsoil law has a Mohr-Coulomb
  failure surface at qf (sigyy -369.0125 = -100 - qf in a triaxial test;
  the GNU hyperbola passed it), works on q = sig1 - sig3 (plane strain:
  sigzz intermediate, no plastic strain along it; the GNU used von Mises
  q), and dilates with the mobilized dilatancy angle of Rowe from psi,
  evaluated at the step-start stress (the GNU ignored psi; the manual
  describes only the hyperbola).
- **Fix** (owner: "venga, implementemos"): `plasti.cc` cap `(q - qf)/E50`,
  `hardsoil_q()` = sig_max - sig_min, analytic Mohr-Coulomb flow with
  `sin(psi_m)` (`hardsoil_flow_dir()`, `hardsoil_sin_psi_mobilized()`);
  `stress.cc` gives the rule the step-start stress. New tests
  `hardsoil_failure_dilatancy1` (triaxial, Professional to all printed
  digits) and `hardsoil_failure_plane_strain1` (plane strain, 1e-6),
  RED on master (sigyy -371.77 / -414.00); after the verifier
  `hardsoil_failure_eur1` (Eur = 3 E50) and `hardsoil_failure_psi_large1`
  (psi > phi) for the Mohr-Coulomb edge of the flow. Residual: a true
  triaxial hex8 state (three distinct principal stresses) differs from the
  Professional by about 10 % in the intermediate stress (sigzz -409.8 /
  -456.9; master -776 for sigyy against -1117).
- **Residual closed** (2026-12-19): that hex8 probe had free lateral
  faces, so its cohesionless hardsoil element went into lateral tension
  (sigxx +136 at node 1), where the law does not yield (base <= 0). A
  confined true triaxial hex8 (three distinct principal stresses, m 0,
  psi 0 / 0.3, 200 and 2000 steps) equals the Professional to 1e-5:
  test `hardsoil_true_triaxial1`. In tension the Professional is erratic
  (one probe diverges to sigzz +2690): class D HARDSOIL-TENSION.
- **Result** (node 1 sigyy, GNU / Professional): this model with m 0
  -782.38 / -789.89 (was -742.22, 6 % -> 1.0 %); m 0 with Eur 90000
  -730.37 / -743.58 (C208); m 0.5 -881.07 / -1054.07 (was -802.69; the
  rest is HARDSOIL-STIFF-BASE).

### C206. Plastic returns in plane stress (C204 verifier, 2026-12-17) — RESOLVED (2026-12-17)

- **Symptom**: `group_materi_membrane -yes` with Mohr-Coulomb or the tension
  law: wrong stress and wrong plastic strain normal to the plane when two
  planes are active, without a warning. 120 random paths per case: 80 to 87 off
  with Mohr-Coulomb, 33 with the tension law, 86 with both.
- **Cause**: the edge, apex and corner returns used the 3D stiffness.
- **Fix**: `membrane_condensed_stiffness()` (`stress.cc`). All these paths are
  now exact (1e-8). The Professional is off (class D, MEMBRANE-CORNER).
- **Kept**: a group with only Drucker-Prager is first order in the step, = Professional,
  as von Mises (C69).

### C203. Corners with Lade elasticity still depend on round-off (C200 verifier, 2026-12-17) — CLOSED, known limitation (2026-12-19)

- **Symptom**: `group_materi_plasti_tension` with `group_materi_elasti_lade`:
  at a tension corner the nodes of an element with uniform strain get
  different stresses, up to 2 above a limit of 5 in one deck, without a
  warning. Present before C200. The apex return of Drucker-Prager (C204) is
  not used with Lade either.
- **Cause**: the corner return needs a constant elastic stiffness and is not
  used there; the update returns to one plane at a time.
- **Next step**: iterate the corner return with the stiffness of the returned
  stress.
- **Compressibility**: resolved with C205, its term is now in the stiffness of
  the return (test `tension_corner_compress1`).
- **Severity**: LOW (no existing model combines them). **Effort**: medium.
- **Measured (2026-12-19)**: 40 random strain paths, one hex8, Lade
  1028 / 0.25 / 0.28, tension limit 5, Mohr-Coulomb 0.5 / 10 / 0.1 in half of
  them. 15 end with a nodal principal stress above the limit (up to 8898) or a
  large spread between the nodes of the element (up to 1.3e4). 14 of them
  print the C187 iteration-cap warning ("the stress of these points can be
  off the yield surface"). The 15th (largest nodal value 9.01, spread 18.5)
  is not off the surface: its 8 integration points have a largest principal
  stress of at most 4.55; the nodal value is the extrapolation of very
  different point states. The symptom of the first report (2 above the limit
  at the nodes, no warning) is the same extrapolation. Every integration
  point left off the surface is therefore already reported.
- **Professional 02-08-2026**: also off the limit on the same paths (for
  example 71.7, 1836, 293 for a limit of 5); not a reference (class D
  LADE-TENSION-CORNER).
- **Fix attempted and dropped**: enabling the corner return with Lade and
  restarting it with the stiffness of the returned stress (as C119) diverged:
  46 bad paths, stresses around 1e5. The rank-one term of the Lade compliance
  makes C strongly stress dependent. A correct fix needs an implicit corner
  return solving stress, multipliers and C(sigma) together (Newton) in the
  plastic driver shared by every law.
- **Decision (owner, 2026-12-19)**: not implemented. The risk to the shared
  plastic driver, which matches the Professional for every other law, is not
  worth a combination no existing model uses (Lade appears in 18 of the 1767
  suite inputs and 1 of the 394 Professional examples; Lade with tension or
  Mohr-Coulomb only in the two regression tests `tension_corner_lade1` and
  `group_materi_elasti_lade_mohr_coul1`). Documented as a known limitation in
  the user manual of `group_materi_plasti_tension`.

### C202. `dam_building` misses its own target (2026-12-16) — CLOSED, stale target (2026-12-17)

- **Seen**: the Professional example `test/other/dam_building.dat` asks for
  `sigyy` = -177 +/- 30 at node 1971. The GNU run ends with rc 1 and
  -101.01764. Earlier runs hit a time limit, so nobody had seen the final value.
- **Not a GNU defect**: the Professional 02-08-2026 misses the same target, with
  -101.018 (it prints `Error in calculation` and returns rc 0). The two codes
  agree to the six digits it prints.
- **Scope of the comparison**: only that value. The model uses
  `print_apply -no`, so the Professional writes no `.dbs` and no histories.
- **Not caused by C199**: the binaries before and after it give byte-identical
  `.dbs` files.
- **Cost**: GNU 12 min of CPU; Professional 10 min elapsed, 115 min of CPU.
- **Decision**: no code change. Treat -101.018 as the reference value of this
  model; the origin of -177 is unknown.

### C188. Classic Mohr-Coulomb is erratic at the tensile apex (2026-12-14) — RESOLVED (2026-12-16)

- **Found**: scale probe of C186. One quad4, plane strain, E 1000, nu 0.2,
  `group_materi_plasti_mohr_coul` phi 0.5, c 0.3, psi 0.1, biaxial tension
  (eptxx 1e-3, eptyy 4e-4, 10 steps). Apex c cot(phi) = 0.549. sigxx / sigyy /
  sigzz after C186: 0.485 / 0.420 / 0.367; with E and c times 1e-2
  0.539 / 0.533 / 0.543, times 1e-4 0.641 / 0.641 / 0.641. Professional
  02-08-2026 0.557 / 0.571 / 0.571 (0.558 / 0.573 / 0.574 times 1e-4), also
  off the apex.
- **Extent**: worse than the first probe. Isotropic tension (strain 1e-3 in each
  direction, psi 0.1, 10 steps) gave -5.21 / -3.87 / -1.48, and some cases ended at
  the iteration cap. The Professional gives the apex exactly there, also with
  psi 0.
- **Cause**: the generic flow gradient is not defined at the apex, and the edge
  return of C185 left the trials that cross both edges to it.
- **Fix**: `mohr_coul_edge_dir()` (`stress.cc`): when the two-plane return ends
  beyond the apex, or no edge takes the trial, the direction is
  `D^-1 (sigma_trial - sigma_apex)`, which the driver follows to the apex.
- **Verification**: 33 strain path / psi / step combinations plus two scales whose
  answer is the apex (independent Koiter return in Python) are exact to the
  printed digits. Tests `mohr_coul_apex1/2/3`, RED before. No other suite input
  with the law changes (old/new `.dbs` comparison). Edge trials in the outer half
  of the edge region keep the MC-EDGE-RETURN residual. Independent verifier: no
  blockers; 985,000 random trials, old and new directions equal on every face and
  edge trial. Residual: Lade elasticity needs about 40 steps (dev manual).
- **Severity**: MEDIUM. **Effort**: medium.

### C198. Von Mises result slightly frame-dependent (C195 verifier, 2026-12-15) — RESOLVED (2026-12-15, = Professional)

- **Found**: one hex8, isochoric path rotated 45 degrees about z: p 299.789 in the
  axes frame, 300.009 rotated (q 60 in both). The same before and after C195.
- **Cause**: the 1e-2 central-difference step of the von Mises flow direction
  (C181, chosen to equal the Professional) perturbs each stress component in the
  axes frame; its truncation error is a small volumetric part of the direction,
  and it depends on the orientation of the axes. The elastic part is exact
  (p 400 in both frames with a large yield stress).
- **Professional**: initial stress -300, E 1000, nu 0.25, yield 60, path
  [0.05, -0.2, 0]: p 399.763588 in the axes frame, 400.009685 rotated (exact 400),
  the GNU equal to all printed digits in both frames. Kept (C181).
- **Resolution**: no code change; tests `vonmises_frame_axes1` and
  `vonmises_frame_rotation1` pin both frames to the Professional, note in
  `materi_strain_plasti_vonmises` (user and developer manuals).

### C197. Input error message followed by an unrelated "Error detected for data item" (C195 verifier, 2026-12-15) — RESOLVED (2026-12-15)

- **Found**: `group_materi_elasti_poisson` 0.5 stops with "Error, illegal poisson
  ratio detected." and then "Error detected for data item : node_start_refined /
  record : 1", which is misleading. It comes from `exit_tn_on_error()`, so other
  input checks may show it too.
- **Cause**: `exit_tn_on_error()` prints the GiD files; `print_gid_6()` renumbers
  the nodes and `renumbering()` reads `node_start_refined` of every node, a record
  the initialisation creates. An input check stops before it.
- **Fix**: `exit_gid_geometry_ready()` (`miscel.cc`): the GiD print of an error
  stop runs only when every node has its start geometry (and its dof records when
  there are unknowns). The database print is unchanged.
- **Verification**: `elasti_poisson_illegal1` / `_illegal2` with the new
  `NOT_EXPECTED` marker of `expected_error_ok` (old binary: the line is there;
  new: not); old/new comparison on the 111 expected-error inputs: only these two
  change (other differences are the thread order of error lines, also between two
  runs of one binary).
- **Professional**: writes `<name>_error_flavia.*` (also for an input check) and
  exits with status 0.
- **ERROR-EXIT-PRINT (2026-12-19)**: the GNU writes `<name>_error_flavia.msh` /
  `.res` too (`exit_gid_error_print()`, also through an `on_exit` handler for the
  direct `exit(TN_EXIT_STATUS)` stops; an input check fills the start geometry
  with the input coordinates and dofs 0), keeps the `.dbs` (class C row
  ERROR-EXIT-PRINT) and exit status 1 (owner: "El código de salida debe reflejar
  la realidad, no ser siempre 0"; class D row ERROR-EXIT-STATUS). 115
  expected-error inputs: exit status unchanged; error files for 41 of the 68
  stops where the Professional writes them (the rest: 1D, data part, parallel
  loop). Tests `elasti_poisson_illegal1`, `extrude_error1`.
- **Severity**: LOW. **Effort**: small.

### C196. Incremental laws: a step that starts on the yield surface and crosses it stays elastic (C191 verifier, 2026-12-15) — RESOLVED (2026-12-15)

- **Found**: `camclay_incremental`, q reversed from +100 to -100 at p 100 in one
  step: q ends at -167 (step 0.02) or -301 (0.03) and stays outside the surface;
  `group_materi_plasti_camclay` gives -100. Worse for `tskh` / `aitskh` (bubble
  of about 4 kPa). Also before C190.
- **Cause**: `Forw_eul_substep::calc_results` searches the intersection only when
  f < 0 at the start of the step.
- **Corrected**: when f is not negative at the start and positive at the elastic
  end, the scheme samples the elastic path for a point inside the surface and
  searches the crossing after it. Reversal test `camclay_incremental_reversal1`:
  q -100 (before -200). `tskh` / `aitskh` reversal with step 0.005: within 0.03
  of the step-0.0001 reference (before up to 7.6 off).
- **Severity**: MEDIUM. **Effort**: small.

### C195. Cam-Clay: shear part of the plastic flow twice too large (C191 verifier, 2026-12-15) — RESOLVED (2026-12-15)

- **Found**: q uses only the upper shear components, 3(s01^2+s02^2+s12^2), and
  the flow is the derivative over all 9 components, so the shear flow doubles.
  The same isochoric path rotated 45 degrees about z gives p / q 250.05 / 79.28
  instead of 229.97 / 108.33, in `camclay_incremental` and in
  `group_materi_plasti_camclay`. The same q pattern is in `plasti.cc` for
  gencam_bonded, cap1 and hardsoil.
- **Professional**: frame-independent on the same path (p / q 230.07 to 230.20 /
  107.13 to 107.26 in three frames).
- **Cause**: `C_matrix()` sets C0101 = 2G, C0110 = 0 (symmetric tensors only); the
  numerical gradient of a q that reads only the upper shear components is 6 s01
  in component 01 and 0 in 10, so C:dir doubled the plastic shear.
- **Corrected**: the numerical flow direction is the symmetric part of the
  gradient (`plasti_rule()` GET_FLOW_RULE_GRAD, `Camclay_incremental::give_matrix()`).
  Camclay 230.373 / 107.566 in every frame; camclay_incremental 229.974 / 108.332
  (own integration 229.97 / 108.33). Tests `camclay_frame_rotation1`,
  `camclay_incremental_frame_rotation1`; references of
  `group_materi_plasti_bounda_hardsoil1` (2e-4), `camclay_incremental_threads1`
  and `camclay_incremental_usematrix1` recomputed from their oracles.
- **Severity**: HIGH (frame-dependent result). **Effort**: medium.

### C194. Poisson ratio 0.5 is accepted and gives `nan` (C193 check, 2026-12-15) — RESOLVED (2026-12-15)

- **Found**: one hex8, `group_materi_elasti_poisson` 0.5: all stresses are `nan`
  and the run ends without a message. The Professional stops with "Error, illegal
  poisson ratio detected."
- **Professional limits**: it stops on exactly 0.5 and 1 and runs on 0.4999, 0.6,
  1.5, 0, -0.99, -1 and -1.5 (one hex8, E 1000). The GNU stresses equal the
  Professional ones for every accepted value except -1 (GNU `nan`, Professional
  0; divergence ELASTI-POISSON-MINUS-ONE). Since 2026-12-17 -1 stops too (class A,
  owner; test `elasti_poisson_illegal3`).
- **Corrected**: `check_elasti_poisson()` (`check.cc`, called from `input.cc`)
  stops on 0.5 and 1 with the Professional message. Tests
  `elasti_poisson_illegal1` / `elasti_poisson_illegal2`.
- **Severity**: MEDIUM. **Effort**: small.

### C193. A `nan` result satisfied `target_value` (C192 test, 2026-12-15) — RESOLVED (2026-12-15)

- **Found**: the C192 test passed with a binary that gives `nan`.
- **Cause**: `exit_tn` (`miscel.cc`) tested value<min or value>max, both false for
  `nan`.
- **Corrected**: the value must be inside the range. No other test of the suite
  relied on it (1901 checks OK).
- **Test**: `target_value_nan1`.

### C192. Incremental laws: `nan` or wrong stress in a large step (C190 verifier, 2026-12-15) — RESOLVED (2026-12-15)

- **Found**: 155 random large-step inputs of `camclay_incremental`: 3 failed
  before C190, 2 after C191 (`nan` or no result), and one gave sigxx +21.4
  instead of -68.9, all without a message.
- **Cause**: the Newton search of the intersection with the yield surface
  (`Forw_eul_substep::calc_results`, `plasti_i.cc`) could leave the step
  (alpha outside [0, 1]).
- **Corrected**: bracketed Newton with bisection. 0 of 155 fail. `tskh` /
  `aitskh` are unchanged where the old search stayed in the step; with steps
  10 to 200 times too large 39 of 120 verifier runs change (14 closer to small
  steps, 8 further, the rest within 2 %).
- **Tests**: `camclay_incremental_intersection1`, `camclay_incremental_intersection2`
  (the first gives `nan` before; it fails only together with C193).
- **Not corrected here**: a step from the surface across it (C196, corrected later the same day).

### C191. `camclay_incremental` has the wrong plastic flow direction (C190 check, 2026-12-15) — RESOLVED (2026-12-15)

- **Found**: one hex8, oedometer compression to 3 % from p 100, p0 200,
  `group_materi_elasti_camclay_poisson` 0.25, M 1, kappa 0.02, lambda 0.1. At the
  end p / q = 235.6 / 101.5; `group_materi_plasti_camclay` gives 246.5 / 85.35.
  Isotropic compression agrees. Also before C190.
- **Cause**: `Camclay_incremental::give_matrix` (`plasti_i.cc`) differentiates f
  with p0 depending on p at constant e; the flow direction needs constant p0.
- **Corrected**: flow direction at constant p0, and consistency with the total
  strain change of e, exact for every elasticity (the plastic-strain hardening
  left the yield surface by 3 % with E 40000).
- **Checked**: oedometer p / q = 246.50 / 85.50, a separate integration of the
  equations gives 246.51 / 85.50; undrained critical state p = q = 114.87,
  analytic (before 91.3 / 140).
- **Tests**: `camclay_incremental_undrained1`, `camclay_incremental_oedometer1`,
  `camclay_incremental_stiff_young1`, `camclay_incremental_usematrix1` (the
  verifier found `nan` with the consistent solver matrix). New references in
  four older tests.
- **Not corrected**: shear flow (C195).

### C190. `camclay_incremental` does not update the void ratio in elastic steps (C189 verifier, 2026-12-14) — RESOLVED (2026-12-15)

- **Found**: one hex8, elastic oedometer compression with 2 % volume strain:
  e (`hisv0`) stays at 0.35. p0 follows from e and p, so after elastic
  compression the yield surface is too small. Also before C189.
- **Cause**: `Forw_eul_substep::calc_results` (`plasti_i.cc`) updated the
  history only in plastic steps; the elastic part of a step that crosses the
  surface was missing too.
- **Corrected**: new `Plasti_rule::elastic_hisv`. Isotropic compression from
  p 100 with p0 200 yields at 200 (before 174) and ends at p 269.94;
  `group_materi_plasti_camclay` gives 269.91, the analytic line 269.95 (before
  239.73). `tskh` and `aitskh` derive e from the stress and are not affected.
- **Test**: `camclay_incremental_elastic_void_ratio1` (analytic).
  `camclay_incremental_isotropic1` (analytic) and `camclay_incremental_threads1`
  have new references.

### C189. `group_materi_plasti_camclay_incremental` aborts with the default scheme (C187 verifier, 2026-12-14) — RESOLVED (2026-12-14)

- **Found**: one hex8 from -100, `group_materi_plasti_camclay_incremental 0
  1.0 0.02 0.1 2.0`, no `group_materi_plasti_incremental_fesubsteps`: the run
  stops with `free(): invalid pointer`. Also before C186 / C187. With
  `fesubsteps` 10 it runs (`plasti_cap_warning_incremental1`).
- **Cause** (AddressSanitizer): `Camclay_incremental::inic_hisv` ignored
  `only_substep` and appended two values to the history in every substep,
  read from a dummy of length 1. It now appends only at the start of a step.
- **Also found and corrected**: (1) the state of the incremental laws
  (`camclay_incremental`, `tskh`, `aitskh`) was shared by all threads: 64 hex8
  with 4 threads gave a segmentation fault, an abort or nan with exit code 0;
  it is now `thread_local`. (2) The `group_materi_plasti_incremental_*`
  controls of one group stayed active in groups without them. (3)
  `..._incremental_printf` read an empty vector with `camclay_incremental`.
  (4) Independent verifier: the yield check used the plastic strain increment
  of the previous point or element, so the stress depended on the element order
  and the threads (up to 0.5 of 40), and p0 (`hisv1`) stayed 0 with the default
  scheme. (5) `materi_plasti_incremental_substeps` gave 1 for plastic steps.
- **Analytic**: isotropic compression converges to p = exp((N-1-e)/lambda)
  with the time step (1 % at 10 steps, 0.05 % at 200).
- **Verified**: default scheme sigyy -119.4593, fixed substeps 10 / 100 / 1000 /
  10000: -119.7378 / -119.4814 / -119.4559 / -119.4534. 12 runs with 4 threads
  equal to 1 thread. Tests `camclay_incremental_default_scheme1`,
  `camclay_incremental_isotropic1`, `camclay_incremental_threads1`,
  `camclay_incremental_group_controls1`.

### C180. A `control_repeat` re-entry keeps the start velocities of the previous step (B6 probes, 2026-12-10) — RESOLVED (2026-12-10)

- **Found**: B6 (`ho_mech3` without remeshing). Professional 02-08-2026:
  the repeat of one `control_timestep` index equals two indices (4x4 cut,
  2e-12). The GNU zeroed the start velocities of the first step of an
  index only when `icontrol` changed (C178), so a repeat of the same
  index started from the previous velocities: 1.5e-4 apart.
- **Resolution**: `top.cc` `timestep_control_entry` (set on every control
  index entry, repeat included). Test `control_repeat_first_step_velocity1`.
- **Severity**: LOW. **Effort**: small.

### C183. Local visco tension law differs from the Professional (C164 probes, 2026-12-11) — RESOLVED (2026-12-11, class D)

- **Found**: C164. One bar2, `group_materi_plasti_tension` 1,
  `group_materi_plasti_visco_power` 1 1, E 1000, strain rate 1e-3,
  no nonlocal records (scratch `c164h`, `hl.dat`). Steady flow needs
  eppdot = eta f, so f = 0.001.
  | dt | GNU f | Professional f |
  |---|---|---|
  | 0.1 | 0.001 | 2.33e-4 |
  | 0.01 | 0.001 | -2.55e-3 |
  | 0.001 | -1.1e-13 | 2.5e-4 |
  The GNU backward Euler gives the steady value for dt 0.1 / 0.01 but
  falls onto the surface for dt 0.001; the Professional is off for every
  dt (below the surface while flowing for 0.01). A two-element bar
  (strengths 1.01 / 1.0, dt 0.01) differs by 1 % (kap 0.0014114 /
  0.0014266). This is the remaining `validation_12` gap of C164.
- **Open**: the GNU dt 0.001 branch (why f drops to 0: a rate-independent
  shortcut or an iteration cap) and how the Professional integrates the
  power law; then decide which is the reference (manual 2.2.11:
  eppdot = eta f^p df/dsig).
- **Resolution (2026-12-11, owner: "arreglo GNU y clase D")**: single-step
  probes (scratch `c183/one.py`, one step from an elastic trial f_tr) show
  the Professional map f / f_tr depends only on a = E eta dt and is linear
  in f_tr: backward Euler for a <= 0.5, f 0 for a 1 and 2, overshoot
  (f < 0 while flowing) for a 4, 5, 10, 200. Not converged: class D
  `C183-VISCO-RETURN`. The GNU had three defects, fixed in `stress.cc`:
  convergence on |lambda - rate| (the yield tests accepted f 0 at a 1 and
  a stagnated iterate on the tension cap f -1), the Macaulay rate
  `visco_power_rate()` (p 2 flowed below the surface), always the Illinois
  step inside the bracket (+ the chord of f to 0 when the upper end has no
  rate) and `max_iter_visco` 30. Steady flow now f = rate / eta for every
  dt; test `visco_power_return1`; `group_materi_plasti_visco_power_name3`
  now equals the Professional (sigxx 2.428571). The nonlocal path (fn fixed
  in the step) is unchanged, so the `validation_12` gap of C164 stays.
- **Severity**: LOW. **Effort**: medium.

### C184. `node_lhside` is not printed (C182 probes, 2026-12-11) — RESOLVED (2026-12-12)

- **Found**: C182. The Professional 02-08-2026 prints `node_lhside` in the
  database: 0 for the Bi-CG velocity dofs, the number of adjacent elements
  for the recovered materi dofs (2x2 quad4 probe, scratch `c182`). The GNU
  keeps `NODE_LHSIDE` internal (`database.cc` `external = 0`); its
  incremental strain slots hold `sum volume * w / dt`, not the count.
- **Open**: whether to print it, and with which values for the
  incremental slots (the C182 count would be the stress-slot
  denominator). Output only.
- **Resolved 2026-12-12**: probes c184 (two quad4 of widths 1 and 3,
  elastic and von Mises, Bi-CG and Pardiso) show the Professional count
  is the number of elements, not their volume, for every recovered dof,
  and 0 for the velocity with both solvers. `database.cc` now prints the
  record (`external = 1`; `iteration_start` resets it, so an input value
  is inert) and `post.cc` `node_rhside_recovered_absolute()` sets the
  incrementally recovered slots to the stress-recovery denominator.
  Test `node_lhside1` (RED old binary). Not measured: models without
  `materi_stress`, velocity slots with node springs or contact.
- **Severity**: LOW. **Effort**: small.

### C182. Strain slots of `node_rhside` differ from the Professional (B6 probes, 2026-12-11) — RESOLVED (2026-12-11)

- **Found**: B6. `post_node -node_rhside -sum` over the object of the
  `ho_mech3` 4x4 cut, elastic (probe `b6/el`): velocity and stress slots
  equal to the Professional 02-08-2026 (vely 133435.559933, sigxx
  -4406.32660373), the total strain slots not: GNU about 1e-14 (eptxx
  -7.0e-15, eptyy 3.0e-14), Professional -1.977e-3 / -3.176e-2. Same
  pattern with plasticity (plastic strain slots too).
- **Open**: how the Professional fills the strain rows of `node_rhside`
  (the GNU leaves a zero residual after the nodal strain recovery);
  affects only printed residuals of non-principal dofs, not the solution.
- **Resolution (2026-12-11)**: 2x2 quad4 probes (scratch `c182`, elastic
  and von Mises): the Professional reports for every recovered materi dof
  (stress, total / elastic / plastic strain, kappa, f, work) the absolute
  recovery numerator, the sum over the adjacent elements of their nodal
  values (`node_rhside = node_lhside * node_dof`, `node_lhside` = number
  of elements). The GNU stress and kappa slots already did (absolute
  recovery); the incrementally recovered strain, f and work slots held the
  update residual. `post.cc` `node_rhside_recovered_absolute()` sets them
  after the step to `node_dof * NODE_LHSIDE[stress slot]`. Output only.
  Test `node_rhside_recovered1` (Professional values, RED old binary);
  the `ho_mech3` 4x4 cut sum equals the Professional in every component.
  New: C184 (`node_lhside` not printed).
- **Severity**: LOW. **Effort**: small to medium.

### C181. The Professional flow-rule derivative uses a relative step of 1e-2 (B6 probes, 2026-12-10) — RESOLVED (2026-12-11)

- **Found**: B6. In confined compression with von Mises + Nadai the
  Professional 02-08-2026 plastic strain has a non-zero trace (-1.66e-5
  for |epp| 7.2e-3), growing with (|sig|/|s|)^2. The GNU `plasti_rule`
  central differences with `EPS_SIG 1e-5` give a deviatoric flow. A GNU
  build with `-DEPS_SIG=1.e-2` equals the Professional to 11 digits
  (homogeneous uniaxial and confined probes `b6/e1`) and, with C180, the
  4x4 `ho_mech3` cut to 1e-11.
- **Open**: `EPS_SIG` is used by every law with a numerical flow
  direction: with 1e-2, 22 suite checks change (hardsoil, gencam,
  di Prisco, Mohr-Coulomb exact return, visco, damage, tension). Each needs
  a Professional comparison before the switch. `plasti.cc` now accepts
  `-DEPS_SIG=` for that study (default unchanged).
- **Study 2026-12-11** (scratch `b6/c181.py`: GNU 1e-5, GNU 1e-2 and the
  Professional on the 22 inputs, comments and targets stripped and
  `bounda_unknown` -> `bounda_dof` for the Professional): no global switch.
  - Closer with 1e-2: di Prisco `density2` (sigxx gap 0.019 -> 0.0027),
    `bounda_factor_index1` (node 3 sigxy).
  - Closer with 1e-5: `bounda_index1`, `bounda_hardsoil1`; the exact
    Mohr-Coulomb return (`mc_return_exact1/2`, a deliberate divergence
    MC-RETURN-PRO) moves 5e-5 away from the exact answer with 1e-2.
  - Mixed: `hardsoil_asymptote1` (sigxx closer, sigyy farther), the
    `mhardsoil_plast` family (Professional values from the test notes).
  - Inconclusive (Professional gap far above the 1e-2 shift):
    `maxwell_two_chains_state1` (0.2-0.7 %), `damage_mazars_vonmises1`,
    `group_time_strain_recovery_plasti1`, di Prisco `density1/3` (the
    Professional ignores the density), `maximum_iterations_default1`
    (non-converged points).
  - Not runnable on the Professional (GNU dialect or rejected input):
    `tension_norm2`, `visco_exponential_name2/5`, gencam bonded (3),
    the hardsoil inputs with `number_of_integration_points` and GNU
    `node_dof` order.
  - Only von Mises shows the 1e-2 match to round-off.
- **Decision (owner, 2026-12-11)**: 1e-2 for von Mises only, chosen
  inside `plasti_rule()` from the active law (no input record).
- **Resolved**: `EPS_SIG_VONMISES` 1e-2 in `plasti.cc`; other laws keep
  `EPS_SIG` 1e-5. RED/GREEN test `vonmises_flow_step_confined1`
  (confined compression, Professional node 1 sigxx -1680.377548356; the
  old binary gives -1683.29). `control_repeat_first_step_velocity1` now
  equals the Professional (vely -0.23322513985, kap 0.0261805696167) and
  the plain von Mises bar of `visco_exponential_name2/5` too (eppxx
  -0.666674999844). Re-derived GNU targets with a pre-existing
  Professional gap: `group_time_strain_recovery_plasti1`,
  `maxwell_two_chains_state1`, `damage_mazars_vonmises1`. DIVERGENCES row
  FLOW-DERIVATIVE-STEP removed.
- **Severity**: LOW. **Effort**: medium.

### C178. tutorial_3 / tutorial_4 residual after C97 and C177 (2026-12-10) — RESOLVED (2026-12-10)

- **Measured**: after C97 / C177, tutorial_4 `post_node_result` 299.008
  (Professional 298.978) and tutorial_3 -9.854 (target -6.7, met by the
  Professional 02-08-2026). Bisected by control index (scratch c97b,
  `cut.py`), compared node by node by coordinates and element signature.
- **Causes found, all fixed to the Professional**:
  1. Contact spring friction (`conspr.cc`): the matrix keeps the elastic
     tangential stiffness of a slipping spring (only the force is capped);
     the GNU scaled it by the cap factor and converged to the full slip where
     the Professional stops at its iteration count (excavation probe tE
     equal to 1e-13).
  2. Contact spring direction (`conspr.cc`): a spring with a stored
     direction keeps its orientation when the elements of its node are
     deleted (the side rule turned it around).
  3. Default iterations (`top.cc`, `materi_groundflow_coupled()` in
     `groundfl.cc`): 4 when a group has `-materi` and `-groundflow` and
     `groundflow_pressure` is on (pure groundflow and the static level keep
     2).
  4. Start guess (`top.cc`): the first time step of a `control_timestep`
     index starts its iterations from zero velocities, the following steps
     from the previous velocity (probes tJ / t3n300s equal to 1e-12).
  5. `control_reset_dof` without a value record (`data.cc`): the dofs are
     set to 0 (manual 6.350); the GNU skipped the reset.
  6. `-total_linear` with `materi_strain_total` (`materi.cc`): the old total
     strain is measured from the old displacement, not taken from the ept
     dof, so a step after `control_reset_dof -disx -disy` stays in
     equilibrium (probe r1: top disy 0 as the Professional, the GNU
     re-applied the gravity settlement).
- **Result**: tutorial_3 -6.804379 (Professional -6.804379, disx equal to
  1e-11, stresses to 1e-7; isolated sheet-pile soil nodes disy within 9e-6);
  tutorial_4 298.977 (Professional 298.978). DIVERGENCES row C97-TUTORIAL4
  removed.
- **Tests**: `contact_spring_friction_control_start1` / `_start2` (start
  guess; RED disy 4.8368e-6), `default_iterations_groundflow1`
  (`number_iterations` 4), `control_reset_dof_no_value1` and
  `control_reset_dof_total_linear1` (RED disy 4.374e-4); all targets from the
  Professional 02-08-2026 on the same inputs. The deliberate divergence
  `contact_spring_friction_zero_normal1` (FN = 0) is unchanged.
- **Severity**: LOW. **Effort**: large (investigation).

### C177. Groundflow column: one element strains more than in the Professional (C97 bisection, 2026-12-10) — RESOLVED (2026-12-10)

- **Measured** (probe c97b/min m14: 1 x 8 quad4 column, `-materi
  -groundflow`, `group_materi_density_groundflow 1.937 1.702`, pressure
  reset constant -24.525, elastic `-total_linear`,
  `linear_calculation_apply -yes`, one step): node stresses and pressures
  equal to the Professional 02-08-2026; disy equal up to node 6 (y = 2),
  then a constant offset -3.85e-5 from node 8 (y = 3) up: only the element
  y = 2..3 strains more. Independent of `groundflow_phreatic_level` and of
  the stress resets. Without groundflow (m1) the column is identical.
- First guess: the residual of tutorial_4 after C97 (disy max rel 0.27 at
  node 92). Wrong: the fix leaves tutorial_4 (299.008) and tutorial_3
  (-9.854) unchanged.
- **Resolved (2026-12-10):** the element y = 2..3 crosses the phreatic
  level y = 2.5. The Professional evaluates the total pore pressure at the
  element nodes, capped at 0 there, and interpolates it to the integration
  points: integral 2.4525. The GNU evaluated and capped it at each
  integration point: integral 1.4175. Same load in total, a different
  split between the element's nodes. Now `materi_pore_pressure_nodal()`
  (`materi.cc`) does it as the Professional, for `groundflow_pressure` and
  for the static level (static twin c177/s1, also = Professional). Test
  `groundflow_pore_pressure_nodal1` (RED: node 8 disy -0.0113327 instead of
  -0.0112942).
- **Severity**: LOW. **Effort**: medium.

### C96. Integration-point state of an element added by `control_input` (F5 W1 U6, 2026-11-02) — CLOSED (2026-12-08)

- **Measured** (`control_input2`: one quad4, a second quad4 and two nodes
  added at index 1, two steps): the nodes of the new element agree (sigyy
  20), the shared nodes average to -10 in the GNU and -5 in the
  Professional 02-08-2026. The GNU starts the new element from the node
  values (`element_dof_initialised` 0, as for the elements of the mesh
  operations); the Professional rule is not identified. DIVERGENCES
  `CTRL-INPUT-NEWELEM` (class C).
- **Severity**: LOW. **Effort**: small/medium (measure the Professional
  rule for new elements, then decide).
- **Resolution (2026-12-08, owner: follow the Professional)**: measured
  without motion in the second step (scratch probe, now test
  `control_input_newelem1`): the Professional keeps the old element at
  sigyy -20, starts the new one at 0 and averages the shared nodes to -10
  (eptyy -0.01); the GNU kept them at -20. The Professional rule: a new
  element starts with zero integration-point state. `input_control_input()`
  (input.cc) now writes `element_dof_initialised` 1 for the new elements
  when `options_element_dof -yes`, so `elem.cc` reads their zero
  `element_intpnt_dof`, and registers them as a birth for their first
  step (group.cc `element_recovery_birth_control_input()`), so the
  incremental strain recovery averages the shared nodes as the
  Professional (eptyy -0.01); `control_input2` retargeted to the Professional
  -5 at the shared nodes. DIVERGENCES `CTRL-INPUT-NEWELEM` removed.

### C95. `mrange` and the expanded length of value ranges (F5 W1 U6, 2026-11-02) — RESOLVED 2026-12-08

- **Resolved (Professional 02-08-2026 probes):** a value range is checked on its expanded length when it is used (`range_expand`), not on its words at input; a `geometry_set` range is not checked; a plain node list in `bounda_dof` prescribes every listed node (the GNU stopped). Tests `mrange_value_range_expanded1`, `mrange_value_range_error1`, `mrange_geometry_set1`, `bounda_dof_node_list1`.

- **Measured**: the Professional 02-08-2026 checks `mrange` against the
  words of a value range (`bounda_dof` node list) and against the words
  plus markers and the expanded list of an index range; the GNU does the
  same at input. The expanded length of a value range (`-from a -to b` in
  a node list, expanded at run time in `bounda.cc`, `data.cc`,
  `filter.cc`) is checked in the GNU only against the compiled `MRANGE`;
  whether the Professional checks it against `mrange` was not measured.
- **Independent review (2026-11-02)**: the first U6 probe notes record
  that the Professional does not limit a range inside the values of a
  record such as `geometry_set`, while the GNU checks every integer value
  range of the data part against `mrange` (input.cc); only relevant when
  `mrange` is given. `mrange` / `mstring` written in the data part are
  still rejected, now with "Unexpected end of input" instead of "I don't
  know what to do with" (the names are registered for the initialization
  part). To measure together with the expanded length.
- **Severity**: LOW. **Effort**: small (one probe, then a check in the
  three run-time expansions if needed).

### C94. Automatic time stepping: step-size law differs from the Professional (F5 W1 U4, 2026-11-02) — RESOLVED 2026-11-26 (Professional law, class B triage round 3)

- **Resolution (2026-11-26)**: `top.cc` follows the measured Professional
  law: next step x(1 + (wished - n)/8) below the maximum; at the maximum
  the step is kept, the next one /4 not below the minimal time step, the
  reduced step not written to the history; a step at the maximum of size
  <= minimal time step ends the calculation (`_stop -yes`) or keeps it
  (`-no`); input 1 <= minimum < wished < maximum. The "1.25 / 1.5625"
  ratios below were the unprinted steps at the maximum. The end of an
  interval was aligned the same day (LAST-STEP-STRETCH: stretch only below
  1 % of a step). Remaining:
  `control_timestep_adjust_minimum_iterations` (no observed effect). Tests
  `control_timestep_iterations_automatic_growth1`, `_maximum1`,
  `_minimal1`, `_wished_error1`.

- **Measured** (4x4 quad4 von Mises, `control_timestep 0 0.05 1.`,
  `control_timestep_iterations_automatic 0 1.e-4 1.e-6 0.5`, iterations
  from `control_print_number_iterations`): both codes now stop a step
  after 8 iterations by default (manual 6.387, 2 8 4). The Professional
  grows the step by 1.25 (sometimes 1.5625) after a step that converged
  in fewer iterations than wished and divides it by 4 after a step at the
  maximum; the GNU multiplies by 1 + (wished - iterations)/20 and divides
  by 10. 166 Professional steps against 239 GNU steps to t = 1.
  `control_timestep_adjust_minimum_iterations -yes` (Professional default)
  has no specified rule; the GNU keeps the minimum.
- **Corpus effect of the 2 8 4 default** (omen `u4_runs`, the 17 inputs
  with automatic stepping, before / after `9d0da65`): 14 identical; sfnet
  `truss7` now reaches the maximum, the step is divided by 10 until it is
  below the minimum and the index ends silently at t = 0.069 instead of 1
  (static load: the target disy -1 is still met, rc 0); sfnet `taylor3`
  differs (node_dof up to 1.3 relative; its target fails before and after);
  Professional other `vajont_slope_fs` stopped before at the minimal time
  step (t = 0.16, rc 1) and now runs past 900 s. The Professional has no
  reference for the three (parse error or timeout). A step-size collapse
  ends the index without a message unless
  `control_timestep_iterations_automatic_stop -yes`.
- **Severity**: LOW (results converge; the step sequence and cost
  differ). **Effort**: medium (measure the Professional law on several
  iteration patterns).

### C93. `post_element_force` is 0 with `global_element_dof_apply -no` (F5 W1 U2, 2026-11-02) — RESOLVED 2026-11-27

- **Measured**: quad4 of `control_post1` pulled in y, 5 steps,
  `global_element_dof_apply -no` (= `options_element_dof -no`): GNU
  `post_element_force_result 0` = 0, Professional 02-08-2026 3.2967033
  (the same as with `-yes`; the nodal stresses agree). The GNU evaluates
  the section forces from `ELEMENT_DOF`, which `-no` does not store.
- **Severity**: LOW. **Effort**: small/medium (fall back to the nodal
  stresses, or reject the combination).
- **Resolved 2026-11-27 (class B triage round 3, owner: "si, alinéalo con
  Pro")**: Professional 02-08-2026 probes (quad4, tria3 and hex8
  cantilevers in bending, the bar2 of `post_element_force_1d_length1`,
  `control_post1`): `-no` gives the `-yes` result to 1e-12, so the
  Professional integrates the true integration-point stresses. The nodal
  fallback was measured and rejected (quad4 shear -0.016 against -0.059,
  tria3 normal -0.037 against 0). Fix: an integration-point stress store
  for `-no` filled by `elem()` / `materi()` like `ELEMENT_INTPNT_DOF`
  (`polynom.cc`, `elem.cc`, `materi.cc`) and read by `pef_intpnt_dof()`
  (`calcul_force.cc`). Tests `post_element_force_element_dof_no1`..`4`.
  Found with it: C144.

### C92. Thread overhead; `processors_maximum` default deferred (F5 W1 U2, 2026-11-02) — RESOLVED (F6, 2026-12-07)

- **Resolution (2026-12-07)**: persistent thread pool (9f9e87c), serial
  Bi-CG CSR products below 200 000 matrix entries (a8c90d5) and the
  multithread correctness fixes of F6 (99c6ba7); `processors_maximum`
  now defaults to `-yes` as the Professional. omen: `validation1_steady1`
  16.9 s on 1 thread, 12.5 s on 16; 14 400-element block 38.7 / 21.3 s.
  DIVERGENCES `PROC-MAX` closed.

- **Measured**: `parallel_sys_routine()` creates and joins `nthread`
  pthreads per call and `element_loop()` allocates `nthread` copies of
  the nodal arrays per sweep. `validation1_steady1` (80 elements, 300
  steps): 12.0 s on 1 thread, 15.5 s on 4, 65.5 s on 16 (83 s system
  time; it hits the build_safe timeout). A 22 500-element plastic quad4
  model: 23.2 / 13.7 / 13.5 s (the serial solver dominates beyond 4).
- **Decision (owner 2026-11-02)**: `processors_maximum` is implemented
  but the GNU default stays `-no` (Professional `-yes`) until the thread
  pool of F6; DIVERGENCES `PROC-MAX`.
- **Found with it and fixed**: `force_point` was added once per thread
  (`force_point_threads1`).
- **Corpus A/B, same binary, 1 vs 4 threads (omen `mt_runs`, after the
  force_point fix)**: tests whose final `.dbs` differ by more than 1e-6
  relative: Professional other 60/330 (`interface_patch` and `patch1`
  abort with signal 6; node / post values off by > 1 % in `force2`,
  `incnav5`, `ground11_phreatic_level`, `distri3`, `ground6`, `force4`,
  `ground4`, `excavate1`, `ground8`, `mohr_coul_direct4`, `bimet1`,
  `matrix3`, `ground11_nonsaturated`), sfnet 41/197 (`taylor3`,
  `examp16`, `force2`, `examp17`, `incnav5`, `examp18`), test-2026 50/294
  (the `reduced_*` family and `spring_oblique_free1` in the residual
  norms), test-2014 6/244; the rest are round-off or residual-norm
  (`post_node_rhside_*`) changes. Multithreaded runs are therefore not
  reliable yet: F6 must make them equal to the single-thread results
  before `processors_maximum` can default to `-yes`.
- **Independent review of `1a4cb7d` (pre-existing thread hazards, for
  F6)**: `parallel_contact` calls `area_node_dataitem()` (contact.cc:141)
  once per thread, an idempotent but redundant and unlocked whole-mesh
  sweep of database writes (it can abort with "Data is allocated in a
  parallel loop" when a target record is new); `parallel_new_dof_before`
  PUTs `NODE_INERTIA` (VERSION_NEW) inside the parallel region;
  `parallel_post_node` (post.cc:294-330) re-partitions through the shared
  `inext` counter in a `for(;;)` loop (fragile coverage with more than one
  thread). A restart from a `.dbs` carries the `options_processors` value
  of the machine that wrote it.
- **F6 unit 1 (2026-12-07, odd/tasks/f6-multithread.md)**: re-measured on
  17bc465 (local 1 vs 4 threads, Professional test/other, test-2026, sfnet,
  test-2014): no abort, one real race (`node_force_inertia`); fixed with the
  map hazards (support-edge output, contact now serial, post_point element
  choice, thread_local routine stack). Remaining differences are round-off
  amplified. Left: the thread pool, then the default.
- **Severity**: LOW. **Effort**: medium (F6: persistent pool, buffers
  allocated once, then flip the default).

### C90. `control_print_history` file names differ from the Professional (F5 W1 U3, 2026-11-02) — RESOLVED 2026-11-25

- **Resolution** (owner 2026-11-25: follow the Professional): names
  `<record>[_<index>][_<item>].his` (index left out for a record without
  index, number for a record of length 1), `smooth_` prefix, lines in
  `%.12e`, no smoothed file of an integer record; byte-equal to the
  Professional 02-08-2026 (`test-2026/control_print_history_names1`).

- **Measured**: `control_print_history 0 -post_point_dof 0 -disy` writes
  `disy0.his` in the GNU and `post_point_dof_0_disy.his` in the
  Professional 02-08-2026; `-post_element_force_result 0 0` writes
  `00.his` / `post_element_force_result_0_0.his`. The contents (time,
  value) are equal; both append to an existing file.
- **Impact**: scripts reading the Professional history files do not find
  the GNU ones; two GNU history items with the same dof and index (e.g.
  `-post_point_dof 0 -disy` and `-node_dof 0 -disy`) may share one file.
- **Severity**: LOW. **Effort**: small (file name builder of the history
  print; check the corpus scripts that read `.his` names).

### C91. A switch value read into a DOUBLE PRECISION record is stored as a raw enum (F5 W1 U3, 2026-11-02) — RESOLVED 2026-12-08 (prints `-yes` as the Professional, with C150)

- **Measured**: `force_edge_water 10 -yes` (test-2026
  `phreatic_static_submerged1`) is accepted into the DOUBLE PRECISION
  record `force_element_edge_water` and printed in the `.dbs` as
  `force_element_edge_water 10 -1318`, the enum number of `-yes`; the
  number changes whenever an enum is added (-1312 before F5 W1 U1/U3).
  The calculation is not affected, but the record cannot be read back
  (restart / `.dbs` reuse) and the manual record syntax should be checked.
- **Severity**: LOW. **Effort**: small (check manual 6.5xx syntax of
  `force_edge_water`, reject or convert the switch).

### C87. Free elastic interface in traction: default gap (F4 T6f C60, 2026-10-19) — RESOLVED 2026-10-21 (owner decision: follow the manual and the Professional)

- **Fix (F4 T6f C87, 2026-10-21)**: `interface_element()`
  (`interface.cc`): default gap 0 instead of 1.e20; an opened interface
  (gap or tension limit) skips the Mohr-Coulomb return, has zero shear
  force (record, rhs, history) and `kt * residual_factor` in the
  matrix. Probes with blocks attached (C60 geometry, four node orders,
  kn = kt = 1000, pulled 0.01, slid 0.002): no gap record Professional
  0 / 0 (GNU before 10 / +-2), gap 0 Professional 0 / 0 (GNU before 0 /
  +-2), gap 1.e20 both 10 / +-2, compression both -10 / +-2. The manual
  agrees (6.625 "If you want to allow always tension stresses in an
  interface set gap to, by example, 1.e20"; 6.632 an opened interface
  "does not have stresses"). Tests `interface_tension_default_gap1`,
  `interface_open_gap0_shear1`, `interface_tension_gap1e20_1`;
  `iface_mc_dil_1step` target -1.49338 -> -2.97197 (= Professional),
  `iface_mc_dil` gets an explicit gap 1.e20. Found C89.


- **Measured** (Professional 02-08-2026): one quad4 interface, no
  continuum element, kn = kt = 1000, no `group_interface_gap`, side 2
  moved by 0.001 normal to the interface for the node orders `1 2 3 4`,
  `3 4 1 2`, `2 1 4 3`, `4 3 2 1`. Professional normal stress -1 / 0 /
  0 / -1, GNU -1 / +1 / +1 / -1: the orientation agrees (C60), but the
  Professional carries no tension on the opened interface.
- **Cause (hypothesis)**: the GNU default gap is `1.e20` (always
  closed, `interface_element()`); the manual sentence "if you want to
  allow always tension stresses in an interface set gap to, by example,
  1.e20" suggests a Professional default near 0. Not yet checked with
  blocks attached (the C60 block probes were all in compression).
- **Decision needed**: follow the Professional (default gap 0) changes
  every interface in traction without a gap record. **Severity**: LOW.
  **Effort**: cheap/medium (plus corpus A/B).

### C86. `post_element_force` with truss / beam / spring / interface elements in the selection (F4 T6f LOW queue Q5, 2026-10-17) — RESOLVED 2026-10-19 for trusses and springs (owner decision: follow the Professional)

- **Fix (F4 T6f C86, 2026-10-19)**: `post_element_force_calculate()`
  (`calcul_force.cc`) adds the nodal force of `-truss`, `-spring1` and
  `-spring2` elements (the `element_rhside` of `truss.cc` / `spring.cc`,
  from `ELEMENT_TRUSS_FORCE` / `ELEMENT_SPRING_FORCE`) on the side of
  their centroid. Professional 02-08-2026 probes, all equal: truss on a
  boundary section 100 / 10 / -40, two trusses at an interior section
  node 100 / 10 / -20 (continuum alone 55 / 10 / 2.5), spring2 along the
  section normal 100 / 10 / -40 (spring 55.385), diagonal truss 1-10 100
  / 10 / -40, 3D hex8 strip + truss 100 / 10 / -4 / -40 / 16. Tests
  `post_element_force_2d_truss1`, `_truss_interior1`, `_spring2_1`,
  `post_element_force_3d_truss1`; `post_element_force_2d_beam_error1`
  keeps the beam refusal. A spring1 on a section node counts on the
  positive side (interior probe 100 / 5.496711 / -20); the spring1 and
  oblique-spring section tests were added after C88 fixed the spring
  forces (`post_element_force_2d_spring1_interior1`,
  `post_element_force_3d_truss_spring1`). Not followed: beams and truss-beams (the
  Professional 2D beam carries no force in the probe, no reference;
  BACKLOG C37), contact springs and interfaces (not measured): they stay
  refused, DIVERGENCES C84-REFUSE.

- **Measured** (Professional 02-08-2026, `scratchpad/lowq/q5/`): the C84
  quad4 strip (section x=0, loads 50 / 5 at x=4) plus a `-truss` element
  (E A 1e4) from node 1 (on the section) to node 5: the Professional
  INCLUDES the truss in the section (normal 100 = truss 45 + continuum
  55, shear 10, moment -40 = 45 x (0 - 0.5) + continuum -17.5): the
  analytically correct total section force. A truss that does not touch
  the section (node 2 -> 5) is not counted (100 / 10 / -40 from the
  continuum alone). With `post_element_force_group` excluding the truss
  both codes give 55 / 10 / -17.5. The GNU stops (`Error:
  post_element_force does not support element : 5`).
- **Not measured**: beams, springs (`-bar2` springs are refused by the
  Professional in 2D), contact springs, interfaces.
- **Decision needed**: the Professional neither ignores nor mistreats the
  truss, so the plan rule (follow if ignored, stop if wrong) does not
  apply: implementing the inclusion means adding the structural-element
  nodal forces (truss: N along the axis; beams: shear and moments) of the
  elements with a node on the section. DIVERGENCES C84-REFUSE.
- **Severity**: LOW. **Effort**: medium (truss cheap, beams/interfaces
  need probes).

### C84. `post_element_force` 2D/3D section on non-tensor elements and in 2D (F4 T6f C66, 2026-10-16) — RESOLVED 2026-10-17 (`f2ae525`)

- **Follow-ups (F4 T6f LOW queue, 2026-10-17)**: the 1D result is one
  value, as the Professional `force16` (`feafe50`); the refusal of
  non-continuum elements is now item C86.

- **Symptom**: the 2D/3D `post_element_force` path of `calcul_force.cc`
  (the element scan near line 2800) chooses `npol` 2 for
  `quad4/tria3/hex8/bar2` and 3 otherwise, builds the rule with
  `msf_element_rule()` (a tensor-product rule) and integrates the
  ELEMENT_DOF stresses with the quad/hex helpers
  `msf_element_internal_forces_2d/3d()`, whatever the element type. A
  tria3, tria6, tet4, tet10, prism6 or prism15 therefore uses
  quad/hex shape functions, a 2x2(x2) / 3x3(x3) point count that is not
  the element's, and reads ELEMENT_DOF slots past its real points.
  Probe (2026-10-16, `scratchpad/c66/pef/`): `tpef_force10` (cantilever,
  load (0,1000,-123.4), section at the fixed face) with each hex8 split
  into 6 tet4: GNU normal 3143.4 / shear1 -539.4 / moment1 -16896;
  Professional 02-08-2026 -123.4 / 1000 / -100000 (= the hex8 of both
  codes). 2D: the GNU requires 7 values in the record while the
  Professional accepts 6 (`n_x n_y s0_x s0_y mid_x mid_y`) and rejects
  a 7th; the GNU skips the 6-value record ("invalid length") and with
  7 values prints NaN for every result, quad4 included. The
  Professional gives normal 100 / shear 10 / moment -40 for a 4x1
  cantilever strip of quad4 and of tria3 (exact by equilibrium).
- **Cause**: the section device was written and measured for
  quad4/quad9/hex8/hex27 (the support L5 helpers) and its 2D record
  length was never checked against the Professional.
- **Next step**: per element type, integrate B^T sigma with the
  element's own shape functions and `pol()` rule (or reuse the element
  internal-force assembly); accept the 6-value 2D record; find the 2D
  NaN source; tests from the probes above.
- **Severity**: LOW (post-processing only, wrong numbers without a
  warning). **Effort**: medium.
- **Resolution** (F4 T6f C84, `f2ae525`): manual 6.927 gives the 2D
  record as 6 values (no input of the corpus, test-2014, test-2026 or
  sfnet used 7; the Professional `force14`/`force15` use 6), so the
  GNU follows it: `input.cc` stops in the data part on a wrong count
  (`Number of data values expected : 6`, 12 in 3D, 2 in 1D, as the
  Professional) and the 2D result has the Professional 3 values
  (normal, shear0, moment0). The 2D NaN was the stress copy (`sxx sxy
  sxz` in a 6-stride array read as `sxx syy sxy` with stride 3). The
  non-tensor continuum elements (tria3, tria6, quad16, tet4, tet10,
  prism6, prism15) and every 2D element of an axisymmetric group
  integrate with `pol()` and the `ELEMENT_DOF` stresses of their real
  points (`pef_element_internal_forces_pol`; axisymmetric: ring forces
  with the hoop term); quad4/quad9 plane and hex8/hex27 keep the
  tensor helpers (hex8/hex27 byte-identical). With elements on both
  sides of the section (no `post_element_force_normal`) the result is
  the mean of the positive side and the negated negative side (the
  plain sum cancelled; Professional corpus `force14`/`force15` now
  equal). Other elements are
  refused with an error (Professional not measured: DIVERGENCES class
  B C84-REFUSE). Professional = GNU on every probe (tet4, tet10,
  prism6, prism15 cantilever -123.4 / 1000 / -100000; quad4, tria3,
  quad9, tria6 strip 100 / 10 / -40; axisymmetric quad4, quad9, tria3,
  tria6 ring strip, normal 100; interior strip section 100 / 10 / -20;
  reversed normal). Tests `test-2026/post_element_force_*` (14, RED on
  `54b8170`).

### C83. tria3 / tet10 `-maximal` point counts and the axisymmetric tria3 `-maximal` (F4 T6f C67 remainder, 2026-10-16) — RESOLVED 2026-10-16 (part 2, `72f78bd`; part 1 decided: deliberate divergence from the manual, class A)

- **Symptom**: manual 6.623 specifies "a four-point integration scheme"
  for the tria3 `-maximal` and "a ten-point scheme" for the tet10
  `-maximal`; the Professional 02-08-2026 uses 3 points at the nodes and
  5 points (Keast), and so does the GNU (no difference between the codes
  in a plane group). In an axisymmetric group the GNU `pol()` forces the
  1-point rule for every tria3; the Professional keeps the 3 nodal points
  for `-maximal` and switches to 1 point only in an element with a node
  on the axis (like C71); nodal stresses of the probe 3 % of the scale
  apart.
- **Decision** (owner 2026-10-16): part 1, keep 3 / 5 points (GNU =
  Professional), deliberate divergence from the MANUAL: the manual gives
  no weights and the classic 4-point degree-3 triangle rule has the
  negative -27/48 centroid weight rejected in C82. A positive 10-point
  degree-3 tet rule exists (Keast 1986: (a,b,b,b) a=0.5684305842 weight
  0.2177650699 + 6 edge midpoints weight 0.0214899534, normalised to 1)
  but no version uses it; the 10-node nodal rule is not positive (vertex
  weight -1/20). Part 2, follow the Professional.
- **Resolution** (part 2, `72f78bd`): `pol()` no longer forces 1 point
  for an axisymmetric tria3; `-maximal` keeps the 3 nodal points and an
  element with a node at |r| < EPS_COORD gets the 1-point centroid rule
  (Professional probes: the same per-element node-radius switch, as C71 /
  C80). Why the GNU forced 1 point: the line is in the 2016 initial
  import without a comment; the only reason found is the r=0 hoop
  singularity (h/r infinite, volume 0 -> NaN, C71), which the on-axis
  switch avoids. Default and `-minimal`: 1 point in both codes
  (unchanged). Recovery unchanged (tria3 1/3-point branch of
  `sri_stress_recovery_weight()`). 27 tria3 probes (plane, axisymmetric
  off/on the axis, 3 methods x 3 point values) = Professional within
  3.1e-12 (before 3.2e-2). Test `test-2026/recovery_tria3_axisym_maximal1`.
- **Severity**: LOW (non-default options). **Effort**: cheap.

### C82. `prism15` `group_integration_points -minimal` (F4 T6f C67 remainder, 2026-10-16) — DECIDED 2026-10-16 (deliberate divergence, class A)

- **Symptom**: the Professional 02-08-2026 integrates a prism15 with
  `-minimal` with 8 points: the 4-point degree-3 triangle rule (centroid
  weight -27/48, three points 25/48) x 2 Gauss levels, recovered with the
  physical linear fit. The GNU keeps 21 points (the record is not
  branched on); nodal stresses of the probe differ 0.9 % of the scale.
- **Analytic check**: the 8-point element stiffness of a distorted
  prism15 has 3 NEGATIVE eigenvalues (the negative centroid weight); the
  rule is not positive definite, unlike the 21-point rule (6 zero
  eigenvalues, the rigid modes).
- **Decision** (owner 2026-10-16): keep 21 points, deliberate divergence
  (class A; DIVERGENCES C82, SEGUIMIENTO Descarte); docs only.
- **Severity**: LOW (non-default option). **Effort**: cheap (docs) /
  cheap (code, if followed).

### C66. tria6 integration rule differs from the manual and the Professional (F4 T6f, 2026-10-11; re-scoped 2026-10-16) — RESOLVED 2026-10-16 (`175faf1`; lumping: deliberate divergence TRIA6-HRZ, class A)

- **Symptom**: two-tria6 probe (`test-2026/tria6_nodal_recovery_mean1`):
  displacements, integration-point and single-element nodal stresses
  differ 1e-6..2e-5 relative from the Professional 02-08-2026 (the
  nodal recovery itself is the same mean). The tria3, tet4 and bar2
  probes agree to 1e-13.
- **Cause (hypothesis)**: the tria6 6-point nodal rule weights
  (`polynom.cc`, corner weight `EPS_TRIANGLE` 1e-6, mid-side 1/3-1e-6)
  or a different Professional tria6 rule.
- **Cause (measured 2026-10-16, F4 T6f C67 remainder)**: a different
  rule. Manual 6.623: "For -tria6 elements a seven-point scheme will be
  used for -maximal and a four-point scheme will be used with -minimal";
  the Professional does exactly that (default = `-maximal`), recovers
  the points with the physical linear fit (residual 5e-13) and the
  arithmetic mean, and accepts axisymmetric groups (7 / 4 points). The
  GNU uses its 6 nodal points for every value (exact for the degree-2
  stiffness of a straight-edged element, hence only ~1e-5 apart there)
  and refuses axisymmetric tria6. On a curved, distorted 12-element mesh
  the nodal stresses differ 7.7 % (`-maximal`) / 9.5 % (`-minimal`) of
  the scale.
- **Professional lumping (measured 2026-10-16, F4 T6f C66)**: one
  element, density 1, E 1e-9, a unit point force at one node with every
  other node fixed, one step dt 0.01, m = F dt / v (the same method as
  `tet10_mass_hrz1`); `condif` capacity cross-checked with a point heat
  source. The Professional uses the ROW SUM of the consistent mass for
  every element, independent of `group_integration_points`:
  - tria3 A/3, quad4 A/4, quad9 A/36 / A/9 / 4A/9 (corner / mid-side /
    centre), tet10 corner -V/20 and mid-edge V/5 (as recorded in C31):
    the same as the GNU, except the tet10 (GNU HRZ, TET10-HRZ).
  - tria6 plane, default / `-maximal` / `-minimal`: corner 0 (< 1e-11;
    a free single-element dynamic step fails with a Pardiso zero pivot),
    mid-side A/3. Total A.
  - tria6 axisymmetric (r = 1..2, velocity and capacity alike): corner
    2 pi A (r_i/30 - (r_j + r_k)/60), i.e. -pi/60 at the two r=1
    corners and +pi/30 at the r=2 corner; mid-side 1.466 / 1.257 /
    1.466. Total 2 pi A r_c. Negative corner masses away from the axis.
  - GNU HEAD (6 nodal points): corner 5e-7 (the 1e-6 corner weight),
    mid-side A/3; axisymmetric refused.
  Candidates for the plane unit tria6 (A = 1/2): row sum 0 / 1/6
  (Professional), HRZ A/19 / 16A/57 (0.0263 / 0.1404), nodal quadrature
  ~0 / 1/6 (GNU), equal split A/6.
- **GNU lumping sites with an interior tria6 rule**: `general.cc`
  inertia block, `weight = h[inol]` (row sum): the principal dofs
  (`materi_velocity`, `condif_temperature`, `groundflow_pressure`,
  `wave_fscalar`) and the h-weighted state dofs (density, history
  variables, hypo/camclay histories, `plasti_f`, softening variables,
  strain energy, intergranular and model-specific plastic strains, void
  fraction, work) get zero (plane) or negative (axisymmetric) corner
  entries. The recovered dofs (stress via `sri_stress_recovery_weight()`,
  strains, kappa, kappa_shear, cap1, damage, rho, Maxwell via
  `strain_recovery_weight()`) use the per-element fit F/volume and are
  not affected. `calcul_force.cc` lumped shares (1D only),
  `elem.cc` relaxation and `interface.cc` storage are not affected.
- **Gate (2026-10-16)**: stopped before any source edit. Following the
  Professional lumping gives zero (plane) or negative (axisymmetric)
  corner masses, which the gate excludes.
- **Next step (owner decision)**: adopt the manual 7 / 4-point rule with
  the linear-fit recovery (the recovered dofs are unaffected), and lump
  the h-weighted dofs of the tria6 with HRZ (corner A/19, mid-side
  16A/57 plane; r-weighted diagonal scaled to 2 pi A r_c axisymmetric),
  a deliberate divergence like TET10-HRZ; or keep the GNU 6-point rule
  (class A). The tria6 corpus cases must then be re-checked against the
  Professional.
- **Status**: **RESOLVED 2026-10-16 (F4 T6f C66 phase 2, `175faf1`)**,
  owner decision 2026-10-16: the manual rule (7 points default /
  `-maximal`, 4 points `-minimal`) with the Professional physical
  linear-fit recovery and arithmetic mean; axisymmetric tria6 accepted
  (Professional: no rule switch and no h-average in an element with a
  node on the axis, the points are interior, no NaN); HRZ lumping of the
  h-weighted dofs (plane corner A/19, mid-side 16A/57; axisymmetric
  r-weighted diagonal scaled to 2 pi A r_c; the same for every rule),
  deliberate divergence TRIA6-HRZ (class A). Every probe node = the
  Professional within 3.1e-10 of the scale. Tests `recovery_tria6_curved1`,
  `recovery_tria6_minimal1`, `recovery_tria6_axisym1`, `tria6_mass_hrz1`,
  `tria6_mass_hrz_axisym1`. Corpus: omen A/B c66_runs vs c83_runs (997 runs): changed `tria6` (pro_other and sfnet copies; control_mesh_split quad9 -> tria6, uniform stress, node_dof change 3.3e-10, vs Professional 4.67e-5 before and after) and `tria6_nodal_recovery_mean1` (5.1e-6, now = Professional within 5e-10); only-new the 5 tests; `slope_classical_numerical` (584 tria6, TIMEOUT 120 s on both) rerun with 1800 s: collapse factor old 1.26297 / new 1.26265 / Professional 1.27045 (-0.59 % -> -0.61 %, step-control level), final nodal stresses vs the Professional 20.8 -> 0.25 of the column scale (toward the Professional). Follow-up C85 (groundflow
  velocity numerator, condif absorption).
- **Severity**: LOW. **Effort**: cheap/medium.

### C85. tria6 h-weighted lumped terms outside the HRZ conversion (F4 T6f C66 phase 2, 2026-10-16) — RESOLVED 2026-10-17 (F4 T6f C85)

- **Symptom**: two h-weighted lumped terms were not converted to the
  tria6 HRZ weight because their files were outside the C66 work unit:
  (1) `groundfl.cc` groundflow velocity numerator `volume * h * (...)`;
  `general.cc` therefore keeps `h` for `groundflow_velocity`, whose
  tria6 corner denominator `sum volume h` is 0 with the 7 / 4-point
  rules (a tria6 groundflow velocity is singular at the corners; no corpus
  case uses it); (2) `condif.cc` lumped absorption
  (`volume * h * condif_absorption` on the diagonal): ~0 at the tria6
  corners, as with the old nodal rule.
- **Resolution** (owner decision 2026-10-17, F4 T6f C85; class A
  TRIA6-HRZ extended): `groundfl.cc` and `condif.cc` use
  `lumped_hrz_active ? lumped_hrz_weight[inol] : h[inol]` (the
  `materi.cc` `h_lump` pattern) and `general.cc` drops the
  `groundflow_velocity` exception. Tests (hand targets, RED on
  `c6fa9aa`, GREEN): `test-2026/tria6_groundflow_velocity_hrz1` (linear
  pressure, k 10: gvelx 10 at every node; before corners 35.2 / -40 /
  -144 / -368, 0/0 round-off), `tria6_condif_absorption_hrz1` /
  `_axisym1` (dT/dt = -T, one implicit step dt 0.1: 1/1.1 at every node;
  before plane corners 0.9955 / 1.0027 and mid-sides 0.8946 / 0.8934,
  axisymmetric corners up to 1.137). Other elements: `lumped_hrz_active`
  0, unchanged (quad4 control in the absorption tests; corpus A/B).
- **Severity**: LOW. **Effort**: cheap.

### C65. Professional `post_point_dof` at a node differs from its own `node_dof` (F4 T6f, 2026-10-11) — DEFERRED (class B, F4 T6f LOW queue, owner plan 2026-10-17) — DECIDED 2026-11-25 (class A PPD)

- **Deferred (2026-10-17)**: Professional-side post-processing inconsistency, folded into
  DIVERGENCES PPD (the Professional evaluates post points from the
  element-local recovered value); no GNU change planned.

- **Symptom**: Professional `validation_14`: `post_point_dof` at the
  coordinates of a node gives `eppxy` 0.00815 while its `node_dof` at that
  node is 0.01400. GNU interpolates the nodal field, so its post point at
  a node equals its `node_dof`. Consistent with the known AUDIT section 5
  item (the Professional evaluates post points from the element-local
  recovered value, `element_dof`); which element value (or combination)
  it uses at a shared node is not identified.
- **Next step**: identify which element the Professional uses (lowest
  number, first found) on a two-element probe; decide whether to follow.
- **Severity**: LOW (post-processing only). **Effort**: cheap.

### C64. quad4 per-element recovery of the Professional: linear `1,xi,eta` least squares? (F4 T6f, 2026-10-11) — RESOLVED 2026-10-12 (F4 T6f K21 WU1)

- **Resolution**: the Professional fits `1,x,y` in PHYSICAL coordinates
  (quad4 2x2, quad9 2x2; 1-point quad4 = point value; axisymmetric
  element with a node at r=0: `sum h sig / sum h`), measured exact on
  `tube1`, `examp1`, `incnav4` and distorted probes. Implemented per
  element in `miscel.cc` `recovery_fit_factor()`; tests
  `test-2026/recovery_*`. The natural `1,xi,eta` fit matched 92/95
  `validation_14` elements because it equals the physical fit on
  (near-)parallelograms. Remaining types: C70 (resolved 2026-10-13).

- **Symptom**: on a Drucker-Prager variant of `validation_14` (quad4,
  2x2 Gauss) the Professional per-element nodal values (`element_dof`
  from `element_intpnt_dof`) are reproduced exactly in 92 of 95 elements
  by a linear least-squares fit `1,xi,eta` of the 4 Gauss values; GNU
  uses the bilinear interpolation `1,x,y,xy` (`miscel.cc`
  `sri_recovery_factor()`, table type 0), as documented in
  `integration_quadrature_and_stress_recovery.md` section 2 (identified
  on probes that may have had no `xi*eta` stress mode). Related: C42
  (physical vs natural coordinates). The kappa probe of F4 T6f WU2
  (`test-2026/kappa_ip_state1`) shows the same signature: reactions equal
  the Professional within 1e-4, nodal sigyy/kap a few per cent off.
- **Next step**: an elastic quad4 probe with a non-zero `xi*eta` stress
  mode (e.g. pure bending of a single quad4) to discriminate the two
  operators; then decide together with C42 (cd_method exit code).
- **Severity**: LOW (nodal output only; the solution is unchanged).
  **Effort**: cheap probe, medium fix.

### C63. `post_node_rhside_fixed` of Pro `slide4` differs from the Professional (F4 T6e, 2026-10-11) — RESOLVED 2026-11-05 (by C110)

- **Resolved by C110 (2026-11-05):** `post_node_rhside_fixed_free()` is re-run after the post-solve pass; Pro `other/slide4` now gives `post_node_rhside_fixed` -0.00577060705357 0.00999500249875 = Professional -5.770607e-3 / 9.995002e-3 (= `post_node_result 10`).

- **Re-measured after C62 (2026-10-17)**: unchanged (GNU 3.44044e-3 /
  7.88353e-3, Professional -5.770607e-3 / 9.995002e-3 = its
  `post_node_result 10`, which the GNU reproduces). `post_node_rhside_fixed_free()`
  runs inside the equilibrium iteration on the pre-solve residual, not
  after the post-solve pass. Candidate: call it once more after the pass
  (`top.cc`). DIVERGENCES C63 row added.

- **Symptom**: Pro `other/slide4`: GNU `post_node_rhside_fixed` 3.44e-3 /
  7.88e-3, Professional -5.770607e-3 / 9.995002e-3 (= its
  `post_node_result 10` sum of the top, which GNU reproduces to 1e-9).
  Also different on HEAD before F4 T6e (3.38e-3 / 7.73e-3), so not caused
  by the C53 pass.
- **Cause**: not established (which fixed dofs / which rhside terms the
  sum includes when slide nodes exist).
- **Severity**: LOW. **Effort**: cheap/medium.

### C62. The post-solve pass skips `parallel_new_dof_before`: reported `node_rhside` without node_force / nodal mass terms (F4 T6e, 2026-10-11) — RESOLVED 2026-10-17 (`a2e68b6`)

- **Resolution (F4 T6f LOW queue Q3)**: the pass also lost the
  `bounda_force` loads (`bounda()` assigns them after
  `iteration_start()`; the pass zeroes NODE_RHSIDE and does not re-run
  `bounda()`). `top.cc` restores a snapshot of the iteration's
  post-`bounda()` NODE_RHSIDE and runs `parallel_new_dof_before` in the
  pass. node_dof identical in the whole corpus (omen A/B, 1019 runs);
  node_rhside moved toward the Professional in 62 of the 64 changed cases
  with a Professional run (e.g. `nodfor1`, `truss6`, `interface1` now =
  Professional); `trubea2`/`trubea3` (GNU planar beam, C37, already rc
  1) now report the applied 0.01 at the loaded node. Tests
  `test-2026/node_rhside_post_pass_{node_force,node_mass,bounda_force}1`.

- **Symptom**: an equilibrium iteration runs `element_loop();
  parallel_contact; parallel_new_dof_before; slide(); solve()`; the
  post-solve material state pass (`top.cc`) runs `element_loop();
  parallel_contact; slide(); parallel_new_dof_diagonal` without
  `parallel_new_dof_before`, so the `node_rhside` written by the pass
  (the step output) lacks the `node_force` and nodal mass terms that
  routine adds. Pre-existing since F4 T5 (C35); seen while closing C53.
- **Fix candidate**: call `parallel_new_dof_before` in the pass too
  (check that it does not double-apply anything to the principal dofs),
  then probes + corpus A/B.
- **Severity**: LOW. **Effort**: cheap/medium.

### C61. Interface Mohr-Coulomb under `inertia_apply`: first-step velocity differs from the Professional (F4 T6d, 2026-10-11) — DECIDED 2026-11-28 (class D, owner decision 2026-11-28)

- **Decided (2026-11-28, class B triage round 3)**: re-measured with a modern-syntax `iface_mc` probe (right block pushed by 0.01, volume force 5 in y, dt 0.1). With an elastic interface GNU = Professional. With the interface sliding the interface stress is equal (-0.512195 / 0.512195), and node 6 vely after one step is 0.451220 in the GNU for any iteration count; the Professional 02-08-2026 gives 0.117 / 0.290 / 0.447 / 0.4512195 with 2 / 10 / 50 / 200 iterations (10 steps at 200 iterations: both 2.25125). Rigid-block estimate (5 - 0.512)*0.1 = 0.449. The gap is the Professional global convergence while the interface slides, not inertia: class D (owner: "si, perfecto"). Guard `test-2026/interface_mc_inertia_slide1` (vely 0.451220, shear 0.512195, 1e-5; a wrong target gives rc 1).

- **History**:

- **Deferred (2026-10-17)**: cause not established (interface + inertia first step, medium);
  no corpus case affected. May share the orientation question of C60.

- **Symptom**: probe (two quad4 blocks, quad4 interface kn = kt = 1000,
  phi = 0.785398, c = 0, density 1, `inertia_apply -yes`, volume force
  on the right block, right edge velx -0.1, dt 0.1): after one step
  node 6 vely GNU 0.412250 vs Professional 0.273356; after 10 steps
  -0.105 (GNU, pass on) / -0.098 (GNU, gated) vs -0.0456 (Pro);
  interface shear IP 1 1.65 / 1.84 vs 3.96. Same gap with and without the
  post-solve pass, so it predates C52.
- **Cause**: not established (interface + inertia coupling in the first
  step; candidates: the interface rhs/tangent with the dynamic
  predictor, or the initial acceleration).
- **Severity**: LOW. **Effort**: medium.

### C60. Interface `element_interface_intpnt_stress` normal sign depends on the node order (F4 T6d, 2026-10-11) — RESOLVED 2026-10-19 (owner decision: adopt the Professional rule)

- **Fix (F4 T6f C60, 2026-10-19)**: `interface_orient_normal()`
  (`interface.cc`) points the normal from side 1 towards side 2 by the
  geometry (side-centroid offset of a thick interface plus the attached
  continuum element of each side, `NODE_ELEMENT`); a free zero-thickness
  interface keeps the default normal. Compression is a NEGATIVE normal
  strain for every node order; the tension cut-off now opens on a
  positive strain. Professional 02-08-2026 = GNU on zero-thickness and
  thick interfaces between blocks (four node orders each: -9.999999 /
  +/-2) and on the free interface orientation (-1 under compression for
  `1 2 3 4` / `4 3 2 1`). Test-2026 `interface_orientation_node_order1`
  (RED on 6bc7457: +10 / +10 / 0 / 0; GREEN -10 everywhere). Five
  GNU-authored test-2014 targets written with the old orientation
  corrected (`iface_mc_gap`, `iface_mc_dil`, `iface_mc_dil_1step`,
  `iface_expansion`, `iface_tangref`; details in the developer manual
  `group_interface.md`). Residual: the free interface pulled apart
  carries tension in the GNU and 0 in the Professional (C87).

- **Re-scoped (F4 T6f LOW queue Q2, 2026-10-17, stopped before any code
  change)**: the premise "output-only sign leak" is false. Probes
  (`scratchpad/lowq/c60/`): two quad4 blocks with a quad4 interface,
  right block pushed left. Elastic: Professional normal -9.98 for all four
  node orders (`2 4 9 10`, `9 10 2 4`, `4 2 10 9`, `10 9 4 2`); GNU +9.98,
  +9.98, -9.98, -9.98. With `group_interface_materi_plasti_mohr_coul_direct
  1 0.2 0 0` + `_tension_direct 1 1`: Professional normal -9.98, shear
  2.023 for every order; GNU orders 1-2 = Professional in magnitude
  (sign flipped), orders 3-4 treat the compressed interface as OPEN
  (normal 0, shear 2.027, block stress 4.05 instead of -5.90). The GNU
  internal convention (compression = positive strain, normal from
  the node numbering rule `nodes[ns1] < nodes[0]`) thus changes the
  physics for half the node orders. Free interface without blocks
  (`1 2 3 4`, `3 4 1 2`, `2 1 4 3`, `4 3 2 1`, side 2 pushed down):
  Professional -1 / 0 / 0 / -1 (pure numbering rule; an opened elastic
  interface carries 0), GNU -1 / -1 / +1 / +1. So the Professional
  orients by geometry when continuum elements are attached and by
  numbering otherwise, and an opened elastic interface carries no
  tension. A fix touches the interface orientation (`interface.cc`
  ~210-245) and the tension behaviour: not a cheap item.

- **Symptom**: quasi-static interface probe (quad4 interface between two
  blocks, the right block pushed against the left one, kn = 1000,
  normal displacement -0.01): the Professional 02-08-2026 writes the
  normal stress -10 (compression negative) for every node order of the
  interface element (`2 4 9 10`, `9 10 2 4`, `4 2 10 9`); the GNU writes
  +10, +10 and -10. The shear (4.0 / -4.0) and the nodal results agree.
  `element_interface_intpnt_strain` also differs (GNU writes the last
  step values, SEGUIMIENTO `element_interface_intpnt_strain` PENDIENTE).
- **Cause (hypothesis)**: the GNU internal sign convention (compression
  = positive `strain_normal`, normal orientation from the node numbering,
  `group_interface.md` RF-5) leaks into the output record.
- **Severity**: LOW (output record only). **Effort**: cheap/medium.

### C53. Post-solve material state pass for slide models (`slide4`, F4 T5, 2026-10-10) — RESOLVED 2026-10-11 (F4 T6e)

- **Symptom**: with the ungated pass Pro `slide4` (quad4 on a frictional
  `slide_geometry`, `slide_plasti_friction`, `slide_stiffness`) moved
  away from the Professional (velocity 0.49 relative; before 0.024 sig).
- **Root cause** (read-only investigation, A/B on omen `f4t6e_runs`):
  (1) the pass did not re-apply the slide and contact forces, which are
  added outside the element loop (`slide()`, `parallel_contact`);
  (2) slide law: an absent `slide_plasti_tension` defaulted to
  `sig_t = 0` (a compression-only gap, contrary to manual 6.1044 and the
  code comment), and the friction cap was `max(c + mu*S, 0)` while the
  Professional caps with `c + tan(phi)*|Fn|`; (3) `slide_penalty_law`
  indexed `node_lhside`/`node_rhside` with the node_dof index
  `vel_indx+idim*nder` (the y term went into the eptxx slot of
  test-2014 `node_slide`).
- **Fix**: `slide.cc` (sig_t 1.e300, `|S|` cap, principal-dof index
  `vel_indx/nder+idim`); `top.cc` pass calls `parallel_contact` and
  `slide()` after its element loop; `post_solve_state_pass_gated()` and
  its declarations deleted (DIVERGENCES `POSTPASS-GATE` removed).
- **Verification**: Pro `slide4` = Professional (node 1
  `node_slide_force` -2.11291867e-3 / -1.21989198e-3 vs -2.11291887e-3 /
  -1.21989209e-3; HEAD rc 1); new test-2026 `slide_friction_cohesion1`
  (Pro -2.065482222595e-3; HEAD -0.002 rc 1, GREEN -2.06548203e-3) and
  `contact_block_pass1` (Pro node_dof within 7e-13; HEAD rc 1);
  test-2014 `node_slide` recalibrated to the analytic penalty reaction
  -5e13 + eptxx 0 (owner decision, [CORPUS-STALE-TARGETS](archive/CORPUS-STALE-TARGETS.md) §7). Out of
  scope, recorded: C62, C63.
- **Severity**: LOW. **Effort**: medium.

### C51. Hardsoil yield read the nodal kappa of the previous evaluation of the same step (F4 T5, 2026-10-10) — RESOLVED 2026-10-10

- **Symptom**: test-2014 `mhardsoil_plast` (one quad4, zero total
  strain, initial sigxx -4) alternated with the number of equilibrium
  iterations: kap 0.0030 / sigxx -1.480 with 1 or 3 iterations, kap
  0.0006 / sigxx -2.47 to -2.49 with 2, 4, 8, 20, 50 (`mhardsoil_gp0_off`
  likewise 0.0015 / 0.00029). The F4 T5 post-solve material state pass
  adds one evaluation and flipped both tests to the odd branch.
- **Root cause**: `plasti.cc` `plasti_rule()` takes `gamma_p` from
  `new_unknowns[kap_indx]`, the interpolated NODAL kappa written by the
  previous material evaluation of the step, instead of the step-start
  kappa plus the increment of its own return mapping.
- **Fix**: `stress.cc` `set_stress()` passes the yield rules a copy of
  the unknowns whose kappa and kappa_shear slots are `old + increment of
  this return` (`pl_unknowns`). Also covers the kappa-hardened
  Mohr-Coulomb variants and the von Mises Nadai hardening (same read).
- **Verification**: no Professional oracle (zero field on the converted
  inputs). Identical results for 1/2/3/4/8 iterations with and without
  the post-solve pass; end state satisfies `sigma = sigma0 - C(E50,nu50)
  eps_p` exactly (HEAD did not), `kap = sqrt(0.5 eps_p:eps_p)`, f ~ 1e-8.
  New tests `test-2026/hardsoil_kappa_iterations1/2`. Retarget (project
  owner 2026-10-10, GNU-calibrated, no Pro oracle): `mhardsoil_plast`
  kap 0.00104991 / sigxx -3.11898 (was 0.0006 / -2.44),
  `mhardsoil_gp0_off` kap 0.000494563 / sigxx -1.56781 (was 0.000293 /
  -1.225).
- **Open, same pattern (not changed)**: `plasti.cc` reads other history
  dofs from `new_unknowns` inside the yield rules: the cap `epp_vol`
  (~221), the cap1 `pc` (~282), the void fraction (~957/987). Each needs
  its own probe (iteration-count sweep) before a change. The nonlocal `f`
  (`fn_indx`) is nonlocal by design.
- **Severity**: MEDIUM (iteration-count dependent results). **Effort**:
  cheap.

---

## D. Summary

| id | corpus | item | severity | effort |
|---|---|---|---|---|
| B1 | sfnet | `examp6` remesh node numbering | RESOLVED 2026-12-08 (contact on fixed mesh) | — |
| B2 | sfnet | `examp14` stale target + runtime | LOW | cheap |
| B3 | sfnet | CLOSED 2026-12-22 (stale external target, GNU = Professional on `-updated` and `-total_linear`, no change): `examp17` | LOW | medium |
| B4 | sfnet | RESOLVED 2026-12-10: `examp24` O(N²) mesh mapping and contact search prefiltered, 508 s -> 78 s, identical results | LOW | large |
| B5 | sfnet | CLOSED 2026-12-22 (malformed external target on the `post_node` definition record; `post_node_result` vely GNU -589.395 = Professional -589.346): `ho_mech2` | LOW | medium |
| B6 | sfnet | CLOSED 2026-12-11 (non-remesh model = Professional; remesh GNU-only, class C NEW-MESH-GNU); NARROWED 2026-12-10 (remesh has no Professional reference; non-remesh causes C180 resolved, C181 open): `ho_mech3` model divergence | LOW | large |
| B7 | sfnet | CLOSED 2026-12-22 (stale external input without `materi_strain_plasti`; with it the target is met and GNU = Professional on a fixed mesh; follow_material residual = C222): `ho_mech4` | LOW | medium |
| B8 | sfnet | DECIDED 2026-12-11 (not built, the Professional has no PETSc): `petsc1` PETSc infrastructure | LOW | large |
| B9 | sfnet | CLOSED 2026-12-22 (stale external input without `inertia_apply`, no solver regression; the Professional copy: GNU = Professional, kap 2.50959 vs 2.51096): `taylor3` | LOW | medium |
| B10 | sfnet | CLOSED 2026-12-22 (stale external targets, GNU = Professional or manual, no change): `condif2/3`, `examp1`, `incnav5`, `strconv1` targets calibrated on the legacy `convection_apply -yes` default (K03) | LOW | cheap |
| B11 | sfnet | CLOSED 2026-12-22 (stale external targets, GNU = Professional or manual, no change): `incnav3` target predates the `expansion_volume` inertia density (K04) | LOW | cheap |
| B13 | sfnet | CLOSED 2026-12-22 (stale external targets, GNU = Professional or manual, no change): `axisym3/4`, `contac1/2`, `examp12`, `temp4/5`, `visc_pl2` targets calibrated on the old GNU `-follow_material` default (F3) | LOW | cheap |
| B14 | sfnet | CLOSED 2026-12-22 (stale external targets, GNU = Professional or manual, no change): `calcul1/2`, `ctvmis2`, `examp18` targets calibrated on the old GNU `-size_tot`/`-size_dev` (F4 T6a) | LOW | cheap |
| B15 | sfnet | `truss2`/`truss3` targets calibrated on the legacy `-updated` truss memory default (F4 T6d) — resolved 2026-10-11 (inputs adapted as the Pro copies) | closed | - |
| C1 | sfnet | CLOSED 2026-12-20 (won't fix): `pruebavel` dead/malformed, rejected by every program | LOW | cheap |
| C2 | validation-suite | `groundflow_interface` `gvelx` sign — RESOLVED 2026-11-28 (= Professional 02-08-2026, no difference) | LOW | medium |
| C3 | sfnet | `gforce10` 3D section sign — sign resolved 2026-10-11 (F4 T6a: plot_switch convention, test-2014 input restored, -5000 = Pro); square-face tie kept as deliberate divergence (owner 2026-10-11) | closed | - |
| C5 | — | `contact_target_geometry` index-0 alias — resolved 2026-10-07 (F2 T3a) | MEDIUM | medium |
| C6 | validation-suite | `iface_gen*` generation-coverage gap — resolved 2026-10-11 (F4 T6a: generated elements removed from the inputs) | MEDIUM | cheap |
| C7 | — | Mazars damage vs Pro: Pro equivalent strain weights 4,2,1 (also with plasticity, C7b) — closed 2026-10-12 as a deliberate divergence (class A, F4 T6f); shared non-objective gamma noted, no fix | closed | - |
| C8 | — | default `mesh` `-follow_material` vs Pro `-fixed_in_space` — resolved 2026-10-07 (F3 T2) | MEDIUM | large |
| C9 | — | `-total_linear` + compressibility: Pro time-step dependent (deliberate divergence) — decided 2026-09-29: deliberate divergence (class A, owner; DIVERGENCES C9) | closed | - |
| C10 | Pro `other` | static pore pressure tied to `post_calcul -total_pressure` in the Pro (`excavate1` target) — decided 2026-09-29: deliberate divergence (class A, owner; DIVERGENCES C10) | closed | - |
| C11 | — | `control_materi_dynamic` and implicit truss dynamics vs Pro — resolved 2026-10-11 (F4 T6d) | MEDIUM | medium |
| C12 | — | bicg stop does not abort the GNU on a singular system — closed 2026-10-17 (superseded: re-measured, the Professional 02-08-2026 does not stop either; GNU C77 LU fallback with a warning) | closed | - |
| C13 | — | `control_solver_bicg_stop` at the timestep index: Pro reads index 0 only (deliberate divergence) — decided 2026-09-29: deliberate divergence (class A, owner; DIVERGENCES C13) | closed | - |
| C14 | — | `element_normal`: curved quadratic sides, `node_normal`/`element_boundary`/`global_normal` not implemented (zero normal and plane MC direct return resolved) — CLOSED 2026-11-29 (class D C14-CURVED-NORMAL, `node_normal` printed, `625638a`) | closed | - |
| C15 | — | plane direct cut-off phi_flow factor M/G vs Pro 2 (deliberate divergence) — decided 2026-10-02 (class A, owner; DIVERGENCES C15) | closed | - |
| C18 | — | default memory with `materi_displacement`: Pro behaves as `-total_linear` — resolved 2026-10-07 (F3 T2) | MEDIUM | large |
| C19 | — | explicit `-updated_linear` on `-follow_material`: GNU reference gradient vs Pro current — resolved 2026-10-07 (F3 T2) | LOW | medium |
| C20 | — | `-updated_jaumann` not implemented — resolved 2026-10-08 (F3 T2) | LOW | medium |
| C21 | — | `control_materi_updated_apply -yes`: Pro ignores its manual (deliberate divergence) — decided 2026-10-04 (class A, owner: follow the manual; DIVERGENCES C21) | closed | - |
| C22 | Pro `other` | `hypo12` marginal sigyy target miss after the default-memory change — CLOSED 2026-11-29 (class D C22-HYPO12-DT, `b78c171`) | closed | - |
| C25 | — | uninitialized-buffer audit follow-ups — RESOLVED 2026-12-12 (`efff819` item 1; NODE_EIGEN print, split, mpc, nonloc fixed) | LOW | cheap |
| C26 | — | `control_print_dof -separate_index`: Pro writes one file per dof, GNU one `dof.N` — RESOLVED 2026-11-25 (= Professional) | LOW | cheap/medium |
| C27 | — | FRD/gmsh layout vs Pro (PSTEP per block, `ALL` component, names, extra blocks/fields, multi-component gmsh fields) — RESOLVED 2026-11-25 (= Professional, defects class D) | LOW | medium |
| C29 | Pro `other` | `group_condif_conductivity` per-direction values (condif11) not parsed — CLOSED 2026-11-26 (diagonal anisotropy; Pro uses only the first value, class D) | LOW | cheap/medium |
| C30 | Pro `other` | `mohr_coul_direct4`: Pro does not enforce the interface MC strength (deliberate divergence, GNU = manual 6.632) — decided 2026-10-06 (class A, owner; DIVERGENCES C30) | closed | - |
| C31 | Pro `other` | `tet10` nodal quadrature only degree 1 (`tet10_2` gravity) — resolved 2026-10-09 (F4 T4: Keast 5-point + LSQ recovery + HRZ lumping) | MEDIUM | medium |
| C32 | Pro `other` | `axisym9` (stale row, already = Pro), `distri2` (random generator): not GNU defects — closed 2026-10-09 (F4 T4) | LOW | — |
| C33 | — | `_visco` direct cut-offs: `DTIME` from the previous step, no visco on the principal tension cap — resolved 2026-10-09 (F4 T3) | MEDIUM | cheap/medium |
| C34 | — | direct cut shear plastic strain: Pro twice the tensor value (deliberate divergence) — decided 2026-10-06 (class A, owner; DIVERGENCES C34) | closed | - |
| C35 | — | one-iteration lag of the whole material state (K02, `spring4` 1 iteration) — resolved 2026-10-10 (F4 T5, post-solve material state pass); inertia/slide/contact widened 2026-10-11 (C52, C53) | MEDIUM | medium/large |
| C36 | validation-suite | `young_power` + `young`: Pro adds both stiffnesses, manual says law = modulus (K06) — decided 2026-10-06: deliberate divergence (GNU = manual), no code change | LOW | cheap |
| C37 | Pro `other` | planar GNU beam vs Pro 3D frame beam (`trubea2/3`, K17) — RESOLVED 2026-11-02 (native 3D beam = Professional) | MEDIUM | large |
| C38 | Pro `other` | `control_support_edge_normal_stiffness_freeze` — RESOLVED 2026-11-26 (Professional semantics; `-no` release class D SUPPORT-FREEZE-NO) | LOW | cheap/medium |
| C39 | Pro `other` | K17 residuals: `truss8` birth node resolved 2026-10-06 (death / `-no` resolved 2026-11-26), `update2` resolved 2026-11-28 (edge spatial factors at the reference coordinates), `truss13` resolved 2026-11-27 by C128 (`fa9d9d0`, 5 / 5 = Professional), zero-force truss first iteration only warns (results = Professional) — CLOSED 2026-12-08 (bookkeeping) | closed | - |
| C40 | Pro `other` | element-target contact residuals — RESOLVED 2026-11-26 (single-layer error and hex8 targets = Professional; hex8 x faces class D HEX8-TARGET-X-FACE; target record required class C CONTACT-TARGET-REQUIRED) | LOW | cheap |
| C41 | Pro `other` | `mohr_coul_direct7`: `-total_linear` + velocity `mpc_node_number` tie — tie resolved 2026-10-09 (F4 T2); residual disy/sigzz difference — residual RESOLVED 2026-11-28 (default iterations 3 with an active mpc = Professional) | LOW | medium |
| C42 | Pro `other` | quad4 nodal stress recovery: natural bilinear (GNU) vs physical linear least squares (Pro) — resolved 2026-10-12 (F4 T6f K21: `axisym2` sigzz 10759.2155 = Pro) | closed | - |
| C43 | Pro `other` | memory hogs of the Bi-CG solver (`force11`, `large1`, `ground19`, `mesh_activate1`, `foundation_consolidation_settlement`): resolved 2026-10-09 (F4 T7 A dense n x n matrix, B lazy band retry, C macro per step); solver speed resolved 2026-10-10 (F4 T9: `-matrix_pardiso` -> SuperLU, CSR operator, recovery table); `foundation...` still Bi-CG bound | MEDIUM | cheap/medium |
| C44 | Pro `other` | one-shot mesh records (`control_mesh_macro`/`_copy`/`_mirror`/`_switch`) re-applied on every time step — resolved 2026-10-09 (F4 T7 C) | MEDIUM | cheap |
| C45 | — | `control_mesh_copy`/`_mirror` after the first time step: `node_dof_start_refined` error — resolved 2026-10-10 (F4 T8 `0ca144c`) | LOW | cheap |
| C46 | Pro `other` | `step_start()` mesh residuals — F4 T8: order, move once, switch pair, `mesh_activate1` resolved; move/switch `node_start_refined` deliberate divergences (A, 2026-10-10) — CLOSED: every sub-item resolved or decided, C46c swept 2D run into 3D and decided class D C46c-ROTATE-SWEEP 2026-11-29 (`bd1dbb0`) | closed | - |
| C47 | Pro `other` | `force11` 3D section moment `mom1y_sig` 5.80223 vs Pro 5.76460 — resolved 2026-10-11 (F4 T12: quad9 -> hex27 extrusion shares the inner-plane nodes) | LOW | cheap |
| C49 | — | build at `-O1` — resolved 2026-10-11 (F4 T13: 34 scratch-buffer call sites fixed, default `-O2`, results identical) | LOW | medium |
| C50 | Pro other | `interface_bar2_hex8` extruded/converted interface mesh numbering — RESOLVED 2026-11-26 (mesh F5 T4 U5a; `control_mesh_convert` list semantics, record order and 2D single conversion = Professional) | LOW | small |
| C51 | validation-suite | hardsoil `gamma_p` read the nodal kappa of the previous evaluation (iteration-count oscillation, `mhardsoil_plast`) — resolved 2026-10-10 (F4 T5); cap/cap1/void reads resolved 2026-10-12 (`70235c6`, C68) | closed | - |
| C52 | Pro `other` | post-solve state pass for inertia models (`dynamic3`) — resolved 2026-10-11 (F4 T6d: interface history fix + inertia removed from the gate) | LOW | medium |
| C53 | Pro `other` | post-solve state pass for slide/contact models (`slide4`) — resolved 2026-10-11 (F4 T6e: slide/contact in the pass, gate removed, slide tension default / `\|Fn\|` cap / penalty index) | LOW | medium |
| C54 | — | run-time record names read without a type check into a 1-value dummy (`post.cc`, `print_el.cc`, `repeat.cc`, `data.cc`, `calcul.cc`) — resolved 2026-10-17 (`8edaf3b`: db_type() check, input error; DIVERGENCES C54-TYPE) | closed | - |
| C55 | validation-suite | `print_unknownsrhside()` indexes `node_rhside` (npuknwn values) with `iuknwn` (heap read past the end, wrong column when nder > 1)  — resolved 2026-10-11 (F4 T6a)| LOW | cheap |
| C56 | Pro `other` | input tokens longer than `MCHAR`-1 (`cin >> str`) overflow the parser buffers (`ground19_water_under_dam`, 141-char URL in a comment)  — resolved 2026-10-11 (F4 T6a)| LOW | cheap |
| C57 | Pro `other` | `post_point` on a quad9 -> hex27 extruded mesh — resolved 2026-10-13 (F4 T6f C57: inner-plane `node_start_refined` z; nodal stress part by C70) | closed | - |
| C58 | Pro `validation` | `control_restart` element history after the F4 T6c reset — RESOLVED 2026-11-30: interface/spring/contact-spring/truss histories kept = Pro, damage effective stress now reset = Pro (`control_restart_damage1`), Pro has no tendons; step counters moved to C156 | LOW | done |
| C59 | sfnet | `group_truss_memory -updated` + `materi_displacement` (and `-total*` without it): input error in the Pro — resolved 2026-10-11 (F4 T6d) | LOW | cheap |
| C63 | — | Pro `slide4` `post_node_rhside_fixed` 3.44e-3 / 7.88e-3 vs Pro -5.77e-3 / 9.995e-3 (pre-existing; unchanged by C62) — RESOLVED 2026-11-05 by C110 (= Professional) | LOW | cheap/medium |
| C62 | — | post-solve pass skips `parallel_new_dof_before`: reported `node_rhside` without node_force / nodal mass terms — resolved 2026-10-17 (`a2e68b6`: also the `bounda_force` loads; node_dof unchanged) | closed | - |
| C61 | — | interface Mohr-Coulomb + `inertia_apply`: first-step velocity differs from the Pro (0.412 vs 0.273), independent of the pass — DECIDED 2026-11-28, class D (Professional slow convergence while the interface slides; converged = GNU) | LOW | medium |
| C60 | — | interface `element_interface_intpnt_stress` normal sign depends on the node order — resolved 2026-10-19 (geometric orientation, side 1 to side 2, = Professional for every node order) | closed | - |
| C88 | Pro probe | spring element elongation / tangent / `-spring1` indices — resolved 2026-10-19 (F4 T6f C88: projection on the fixed direction = Professional) | closed | - |
| C87 | Pro probe | free elastic interface pulled apart: default gap and shear on opened interfaces — resolved 2026-10-21 (F4 T6f C87: default gap 0, no stress on an opened interface = Professional) | closed | - |
| C89 | Pro probe | Mohr-Coulomb interface dilatancy with the gap — DECIDED 2026-11-28, class D (gap decision without the dilatant opening = analytic -1493.376; the Professional depends on the gap) | LOW | medium |
| C90 | Pro probe | `control_print_history` file names differ from the Professional — RESOLVED 2026-11-25 (= Professional) | LOW | small |
| C91 | corpus diff | A `-yes` read into a DOUBLE PRECISION record (`force_edge_water`) is stored as a raw enum number — RESOLVED 2026-12-08 (prints `-yes` = Professional) | LOW | small |
| C92 | timing | Threads are created per parallel region (small models 5.5x slower on 16 threads); `processors_maximum` default `-no` until F6 — RESOLVED 2026-12-07 (pool + serial small Bi-CG products, default `-yes`) | LOW | medium |
| C93 | Pro probe | `post_element_force` is 0 with `global_element_dof_apply -no` (Professional 3.2967) — RESOLVED 2026-11-27 (= Professional, `cae4846`) | closed | - |
| C94 | F5 W1 U4 | automatic time stepping law — RESOLVED 2026-11-26 (Professional law; last step of an interval aligned too) | LOW | medium |
| C95 | Pro probe | `mrange` not checked against the run-time expansion of value ranges (Professional not measured) — RESOLVED 2026-12-08 (= Professional) | LOW | small |
| C96 | Pro probe | Integration-point state of an element added by `control_input` differs from the Professional (CTRL-INPUT-NEWELEM) — CLOSED 2026-12-08 (= Professional: new element starts at zero) | LOW | small |
| C97 | Pro example | tutorial_4 runs now (post_point with -force interpolated, = Professional); the nonlinear result differed (quick mode: target -11.04, Professional 298.98, GNU 320.28) — RESOLVED 2026-12-10: `control_reset_value_multi_linear` wrote 0 (table read with length 0); GNU now 299.008, residual split off as C177 | LOW | medium |
| C98 | Pro probe | `print_vtk_coord` / `control_print_vtk_coord -no`: the Professional drops its `coord` point field, the GNU omits `POINTS` — RESOLVED 2026-11-02 (= Professional) | LOW | small |
| C99 | Pro probe | vtk / tecplot file names (`tn<index>.vtk`, `tecplot.plt`) differ from the Professional `<name>.vtk` / `<name>.plt` — RESOLVED 2026-11-02 (= Professional) | LOW | small |
| C100 | Pro probe | `global_element_dof_from_node_dof` default: GNU -yes, manual / Professional -no — RESOLVED 2026-11-03 (default -no = Professional) | LOW | small |
| C101 | Pro probe | `global_node_dof_empty -yes` keeps the displacement (Professional) while the manual zeroes every dof — RESOLVED 2026-11-03 (kept, = Professional) | LOW | small |
| C102 | Pro probe | node only connected to empty elements keeps its velocity in the GNU (Professional 0) — RESOLVED 2026-11-27 (= Professional, `7acfd65`) | closed | - |
| C103 | Pro probe | `dof_element_dof`: the Professional also marks work, f, void -yes — CLOSED 2026-12-06 (only `void` differs: class D VOID-START-LOST, `ccef59d`) | closed | - |
| C104 | Pro probe | `dof_limit`: prescribed value outside its limit, clamped in the GNU post-solve element pass — DECIDED 2026-11-25 (class A DOF-LIMIT-PRESCRIBED, owner, `25581c4`) | closed | - |
| C105 | Pro probe | `element_intpnt_dof` temperature slot 0 with condif + mechanics (Professional interpolated) — RESOLVED 2026-11-27 (= Professional, `571cf4c`) | closed | - |
| C106 | code reading | `control_reset_value_dof` + spatial value record share one buffer (diagram overwritten after the first point) | RESOLVED 2026-12-08 | — |
| C107 | F5 T2 V7 probes | older per-model plastic strain dofs filled for every model with the h_lump weight (Professional: 0 under another model) — RESOLVED 2026-11-04 | LOW | small |
| C115 | C114 verifier | (2026-12-09: detection by the listed bounda index only and per-index factors done, = Professional; camclay M, hardsoil phi/c in qf and hypo deviatoric increments reduced on walls, tests group_materi_plasti_bounda_camclay1/_hardsoil1/_hypo1; 2026-12-10: tension strength times the factor, = Professional, tests group_materi_plasti_bounda_tension1/_tension_factor1) 2026-12-13: hypo wall gap resolved, the Professional substepping is step doubling (tol 1e-3) with a per-step void ratio; hypo1 with a wall = Professional to 2e-5 — RESOLVED 2026-12-13 | LOW | small |
| C116 | F5 T3 D2 | two plasticity models in one group (tension + vonmises) differ from the Professional — RESOLVED 2026-11-27 (Rankine tension = Professional; visco multi-surface class D) | LOW | medium |
| C144 | C93 probes | plastic `global_element_dof_apply -no`: quad4 shear -0.070768 vs Professional -0.060174 (`-yes` equal) — CLOSED 2026-11-29 (merged into class A C136-GEDA-NO-NODAL, `d6eb77f`) | closed | - |
| C143 | LINCALC probes | DECIDED 2026-12-09: class D C143-CONTACT-SPRING-ORIGIN (converged slip equal; user direction turned by the origin in the Professional) | LOW | unknown |
| C142 | SINE0 probes | `groundflow_flux_edge_normal` on one quad4: GNU pres 1, Professional 0.1 — DECIDED 2026-11-26 (the Professional scales the edge flux by dtime; class D GROUNDFLOW-FLUX-EDGE-DTIME) | LOW | none |
| C141 | C50 verifier | RESOLVED 2026-12-03 (= Professional). Normal stress difference = class A C75 (prism6 solid rule); first tangent of a `-prism6` interface now c0-c2 as the Professional | LOW | small |
| C140 | C50 verifier | 2D interface in pure shear transmits no shear stress (GNU 0, Professional -0.506) — RESOLVED 2026-12-03 (= Professional, `0afe23f`) | closed | - |
| C139 | K12 verifier | `post_calcul` item names (`-va0_sig`) not accepted as `target_item` / `control_print_node` input (Professional accepts) — RESOLVED 2026-12-08 (= Professional) | LOW | small/medium |
| C138 | K12 verifier | `MCALCUL` 20: more than 20 `post_calcul` items abort (Professional accepts 24) | RESOLVED 2026-12-08 | — |
| C137 | K12 verifier | `sort()` duplicates an eigenvector for three equal principal values (`-privec` hydrostatic) | RESOLVED 2026-12-08 | — |
| C136 | F5 T4 U9d | `global_element_dof_apply -no` with `-hex27`: nodal stresses up to 1.8 of 20 off the Professional (`-yes` equal) — CLOSED 2026-11-29 (class A C136-GEDA-NO-NODAL, `4c1b7dc`) | closed | - |
| C135 | F5 T4 U9d | Professional `other/map1` hex27 ring: `-disz` 1245 -1.7795e-05 vs -1.9017e-05 (target missed), also without the map — CLOSED 2026-11-29 (consistent quadratic sides, `72b375d`) | closed | - |
| C134 | F5 T4 U9d | `control_mesh_map`: the quadratic result keeps the interpolated linear stresses (15 % on a coarse column, = Professional) — decided 2026-11-11: keep the Professional behaviour | MEDIUM | medium |
| C133 | F5 T4 U9b, U9c | (2026-12-09: area() side tables and face loads done; element_normal / node_normal / node_boundary sides of prism12/15/18, element normals = Professional, class D C133-PRISM-NODE-NORMAL; mpc prism masters machine precision, class D C133-PRISM-MPC-LINEAR; geometry_moving node rule, class D GEOMETRY-MOVING-SAMPLING; refine / split: the Professional has no prism support either) 6.158 control_mesh_convert tria6 -> prism12, prism15 -> prism12 / prism18 done, = Professional; interface prism12 ground flow / heat couplings done 2026-12-09, permeability / conductivity = Professional, capacity class D PRISM12-INTERFACE-CAPACITY; control_mesh_generate_interface: prism15 / prism18 blocks get no interface in the Professional (probe c133i, only converted); the tet10 prism12 is C176; the generate semantics are C176) — RESOLVED 2026-12-10 | LOW | small |
| C132 | F5 T4 U9b | prism18 `group_integration_points -minimal`: GNU 21 points (the C82 rule of the prism15), Professional 8 points with an indefinite stiffness — decided 2026-11-10: deliberate divergence (class A, DIVERGENCES PRISM18-MINIMAL) | closed | - |
| C131 | F5 T4 U9a | RESOLVED 2026-12-09: quad6 in post_force_edge_summed, mesh cut, mpc polish = Professional; geometry_moving and delete_geometry already equal; tendons are a GNU extension (DIVERGENCES TENDON-GNU); element_normal class D C131-QUAD6-NORMAL. Tests quad6_post_force_edge_summed1, quad6_mesh_cut1, quad6_mpc_element_group1, quad6_geometry_moving1 | LOW | done |
| C130 | F5 T4 U8 | RESOLVED 2026-12-09: Bi-CG gives stiffless equations the direct-solver diagonal (no breakdown) | LOW | — |
| C129 | F5 T4 U7 | `bounda_time` limited to 190 values: the Professional earthquake_1-3 (2500 accelerations) stop at input — RESOLVED 2026-11-27 | LOW | medium |
| C128 | F5 T4 U7 | mpc ties of a stiff truss across an interface converge slowly with the default 2 iterations (Pro `truss13`: 3.87 / 6.13 vs 5 / 5) — RESOLVED 2026-11-27 | LOW | medium |
| C127 | F5 T4 U6 | `mpc_element_group` nodes outside the master within eps_iso: extrapolated factors (Pro clamped), corner misses in point_el — RESOLVED 2026-11-27 (= Professional, `79fc9bb`) | closed | - |
| C126 | F5 T4 U5c | `control_mesh_remove -method3` (all nodes with an mpc) not implemented; -method1 matches node numbers — RESOLVED 2026-11-13 (F5 T4 U9f, owner) | LOW | small |
| C125 | F5 T4 U5a | `force_element_edge` (area.cc) has no `-prism6` (Pro `extrude2`); `point_el` prism6 resolved in U5b — CLOSED 2026-12-09 (already fixed by bd1dbb0, = Professional) | LOW | medium |
| C147 | C127 probes | CLOSED 2026-12-04 (class D). The Professional's linear tie of a tria6 master fails the quadratic patch test; the GNU quadratic tie passes (quad9: both quadratic) | LOW | small |
| C148 | round 3 verifier | `mpc_element_group` outside node: RESOLVED 2026-12-04 (tensor masters: window eps times shortest node spacing, closest point; tria3: distance to the renormalized barycentric point) | LOW | done |
| C149 | round 3 verifier | `mpc_element_group` with a tet4 master: CLOSED 2026-12-04, tria3 rule on every face; Professional unsigned volumes = class D | LOW | done |
| C150 | round 3 verifier | keyword values stored as enum numbers in double records (`force_element_edge_water`) shift when the enum grows — RESOLVED 2026-12-08 (with C91) | LOW | small |
| C151 | C68c | global iterations converge slower than the Professional on `group_materi_plasti_mohr_coul_hardening_softening` (2 iterations: GNU sigyy -3.62, Professional -5.83, converged -5.533) — RESOLVED 2026-12-06 (= Professional, `92e8c39`) | closed | - |
| C152 | C89 | RESOLVED 2026-12-03 (= Professional). `element_interface_intpnt_strain` / `_strain_average` accumulated; GNU adds `element_interface_intpnt_strain_increment` | LOW | small |
| RESET-INTERFACE-TIMING | C152 | RESOLVED 2026-12-06 (= Professional): both interface resets once, before the first step of their control index | LOW | small |
| C153 | C41 | RESOLVED 2026-12-03 (= Professional, the tie is inert). A prescribed node that is also an mpc slave: the GNU let the mpc win (value grows with the iterations), the Professional keeps the prescribed value | LOW | small |
| C154 | C39-UPD2 | edge loads on curved `-quad9` sides with a moving mesh: veliy 12.2838 vs Professional 12.2428 in `update2` (suspected chord normal) — CLOSED 2026-11-29 (with C135, `72b375d`; residual class A FOLLOW-MATERIAL-ITERATION) | closed | - |
| C155 | C46c | axisymmetric edge loads lumped at the node radius (`area.cc`): the axis node of a uniformly loaded top gets no load (-0.00074 vs -0.002 analytic) | RESOLVED 2026-12-08 | — |
| VG-KREL | VG-SUCTION-DOF | van Genuchten relative permeability under suction: GNU = manual Mualem formula, the Professional exp(-c ga phi); CLASS D 2026-12-05, default floor 1e-4 converged | MEDIUM | done |
| VG-GSAT-MIXED-GROUPS | VG-KREL | transient nodal groundflow_saturation at nodes of a non-van-Genuchten group: the Professional smooths by iteration count (projection iterations + 1 times per step); CLASS D 2026-12-05 | LOW | done |
| C156 | C58 | RESOLVED 2026-12-03 (= Professional). Professional step counters `number_steps` / `number_timesteps` / `number_timesteps_total` / `number_iterations` absent in the GNU (output only) | LOW | small |
| C159 | F6 | `geometry_moving1` misses its target on 4 threads (pre-existing, found by the solver interface A/B); round-off or thread defect to decide — CLOSED 2026-12-09 (stale target since C145, no thread dependence) | LOW | small |
| C158 | F6 | `syssgi.cc` (legacy SGI build) lacks the serial-call guard of `parallel_sys_next_of_loop()`: the direct `parallel_contact()` call of F6 would get a stale block there | RESOLVED 2026-12-08 | — |
| C157 | C151 | hardening-soil relaxation at zero strain differs from the Professional (`hardsoil_kappa_iterations1`) — CLOSED 2026-12-08 (= Professional: gamma_p, flow, asymptote and history dof, `b75e530`, `c6cf9b9`; class D HARDSOIL-SWITCH-ROUNDOFF) | closed | - |
| C160 | GiD work | CLOSED 2026-12-09: = Professional; the GiD probe model is a mechanism (axial spring2, beam end free) | LOW | — |
| C161 | geometry_list | `geometry_set` with `bounda_time`: Professional temp 1 (time table ignored), GNU 10 — CLOSED 2026-12-09 (not reproducible) | LOW | small/medium |
| C162 | — | (2026-12-09: all `post_global` `*_summed` items done, `post_materi_inertia_summed` = Professional, test post_materi_inertia_summed1) — RESOLVED 2026-12-10: per-node `node_inertia` of the material mass = Professional, test node_inertia_materi1 (was left: class B C162-NODE-INERTIA) | LOW | small |
| C163 | — | `node_convection_apply`, `node_mesh`, `bounda_time_until_value` parsed only (no effect, no warning) | RESOLVED 2026-12-08 | — |
| C164 | — | RESOLVED 2026-12-12: `nonlocal_name` gate and neighbour limits (2026-12-09), fn order (2026-12-11), fn fixed through a step (= Professional, `validation_12` equal to 1e-12, test nonlocal_fn_step1) | LOW | medium |
| C165 | F6 verifier | nested `parallel_sys_routine()` (exit_tn -> post inside a worker) deadlocks (latent) | RESOLVED 2026-12-08 | — |
| C166 | F5 verifier | zero initial di Prisco history aborts on `assert( tmp!=0. )` (plasti.cc:789) instead of an input error | RESOLVED 2026-12-08 | — |
| C167 | — | `control_print_database` other values write `tn.tmp` silently instead of an input error | RESOLVED 2026-12-08 | — |
| C168 | — | `control_print_gmsh` gaps — RESOLVED 2026-12-09 (interfaces, prism6 / bar3 / tet10 `node_boundary`, prism15 / prism18 types, `node_force_edge`, interface views; `node_bounda_force` DECIDED class D C168-GMSH-VIEWS: the Professional block stays zero while the force is applied) | LOW | none |
| C169 | — | CLOSED 2026-12-09: = Professional, the record has no effect in either program | LOW | — |
| C170 | — | `-trussbeam` generation of `control_mesh_truss_distribute_mpc` not implemented — RESOLVED 2026-12-09 (= Professional) | LOW | small/medium |
| C171 | C157 verifier | `materi_plasti_hardsoil_history` + `materi_stress_pressure_history` share `sph_indx`: first-declared history stays 0, not rejected | RESOLVED 2026-12-08 | — |
| C172 | B1 | 2D contact against `geometry_line`: Professional gives no contact in sfnet `contac3` | CLOSED 2026-12-08 (class D) | — |
| C173 | B1 verifier | element-target contact on a fixed mesh drops the prediction after iteration 1 (geometry branch keeps it) | RESOLVED 2026-12-08 | — |
| C174 | C139 probe | `control_print_node` writes every print appended to `<label>.<index>`; Professional one `<label>.0000` file with the last print — RESOLVED 2026-12-09 (= Professional) | LOW | small/medium |
| C175 | until probes | `post_node` length 4: a `-ra -from a -to b -ra` node range stops with "Length too small" (Professional accepts) — RESOLVED 2026-12-08 (= Professional) | LOW | small |
| C176 | C133 probe c133i (2026-12-10) | `control_mesh_generate_interface`: the Professional works on SHARED nodes (same node numbers): it duplicates them for the first-side group (new nodes after the highest, that element reconnected) and writes {new side, original side} (quad4 shared: element 1 -quad4 1 3 19 20, interface -quad4 19 20 7 9, stress -0.8333; quad9 shared: interface -quad6 19 20 21 7 8 9). With already duplicated coincident nodes it generates nothing. The GNU does the opposite: coincident nodes only, and on shared nodes it writes a degenerate interface (-quad4 7 9 7 9, stress 0). Also: quadratic faces give native -quad6 in the Professional (the GNU splits into linear pieces); `control_mesh_generate_interface` implies the 6.158 conversion of the non-interface elements (prism15 -> prism18 without control_mesh_convert, and convert + generate with the same index is an error); prism15 / prism18 blocks get no interface (manual 6.190 "other situations")  — RESOLVED 2026-12-10: shared-node mode = Professional (records equal on 24 probes, other/genera3, other/genera4, tutorial_4 generation; tet10 gives -prism12), coincident mode kept as class C GENERATE-INTERFACE-COINCIDENT | HIGH | medium/large |
| C178 | C97 bisection (2026-12-10) | tutorial_3 -9.854 (target -6.7, met by the Professional) and tutorial_4 299.008 vs 298.978 after C97 / C177. — RESOLVED 2026-12-10: contact-spring slip stiffness and stored direction, default 4 iterations for coupled materi-groundflow, zero-velocity start guess per control index, value-less `control_reset_dof` = 0, `-total_linear` old strain from the old displacement (tutorial_3 -6.804379 and tutorial_4 298.977, = Professional) | LOW | large |
| C186 | C187 trace (2026-12-14) | RESOLVED 2026-12-14: `matrix_eigenvalues` absolute threshold gave wrong principal stresses below ~1e-3 (tension cut at 73 % of the strength); = Professional now | MEDIUM | cheap |
| C187 | owner request (2026-12-14) | RESOLVED 2026-12-14: yield tolerance relative to the stress for the principal-stress laws, warning at the end of the run when the plastic loop ends at its cap | MEDIUM | medium |
| C198 | C195 verifier (2026-12-15) | RESOLVED 2026-12-15: von Mises frame dependence = Professional to all printed digits (the C181 1e-2 flow step); tests pin both frames | LOW | none |
| C197 | C195 verifier (2026-12-15) | RESOLVED 2026-12-15: the GiD print of an error stop waits for the start geometry; no spurious "Error detected for data item" | LOW | small |
| C196 | C191 verifier (2026-12-15) | RESOLVED 2026-12-15: incremental laws: a step from the yield surface across it searches the crossing (before: elastic, outside the surface) | MEDIUM | small |
| C195 | C191 verifier (2026-12-15) | RESOLVED 2026-12-15: numerical flow direction is the symmetric gradient; Cam clay frame-independent (= Professional) | HIGH | medium |
| C194 | C193 check (2026-12-15) | RESOLVED 2026-12-15: `group_materi_elasti_poisson` 0.5 and 1 stop with the Professional input error (before: `nan`); -1 too since 2026-12-17 (class A ELASTI-POISSON-MINUS-ONE) | MEDIUM | small |
| C193 | C192 test (2026-12-15) | A `nan` result satisfied `target_value` (exit code 0) — RESOLVED 2026-12-15 | closed | - |
| C192 | C190 verifier (2026-12-15) | Incremental laws: `nan` or wrong stress without a message when a large step reaches the yield surface — RESOLVED 2026-12-15 | closed | - |
| C191 | C190 check (2026-12-15) | `camclay_incremental` had the wrong plastic flow direction outside isotropic stress — RESOLVED 2026-12-15 | closed | - |
| C190 | C189 verifier (2026-12-14) | `camclay_incremental` did not update the void ratio in elastic steps — RESOLVED 2026-12-15 | closed | - |
| C189 | C187 verifier (2026-12-14) | `camclay_incremental` aborted with its default scheme; incremental laws not thread-safe (crash or nan); controls leaked between groups — RESOLVED 2026-12-14 | closed | - |
| C209 | C138 discussion (2026-12-19) | RESOLVED 2026-12-22 (feature C209: typed access, dynamic buffers, templates; T7 / T11 discarded): `db()` GET has no capacity; a vector accessor and incremental migration would remove fixed record / buffer limits (`MCALCUL`, `DATA_ITEM_SIZE`) and the short-buffer bug class (maintainability) | LOW | large |
| C210 | HSHIS-SHARED-NODE close (2026-12-19) | CLOSED 2026-12-20 (class A, flow at the q = 0 vertex): 3D hardsoil hardening with an intermediate principal stress: sigzz 1.1 %, hshis 0.3 % from the Professional, which flows slightly along the intermediate stress | LOW | medium |
| C215 | C209 T13 writer (2026-12-21) | RESOLVED 2026-12-21: the `post_calcul -materi_stress -force` validator read `ELEMENT` into the buffer holding the target-group list, so after the first target element the other elements went unchecked; the list is now its own vector (leak gone), test `msf_element_type_second_error1` |
| C216 | C209 T13 writer (2026-12-21) | RESOLVED 2026-12-21: every Professional-layout `control_distribute` record (and the GNU legacy path) deleted all `element_distribute` records, so with two distributions on the same elements only the last survived (rc 0, no message), and the pair was written at `element_distribute[length*2]` past a two-long buffer; the manual shows several `control_distribute` blocks. Now `element_distribute(_values)` are variable-length records (integer long records in the C129 store, also copied by `db_copy` / `db_version_copy_data`), replace-or-append per (item, number), `get_group_data` reads them by pointer; test `cdist_two_records1` (both pairs in record order + analytic sigyy). Verified against the Professional 02-08-2026: both distributions kept, in record order (its triplet layout with absolute values is an existing difference, DIVERGENCES DISTRI-RECORDS) |
| C217 | C209 T13 writer (2026-12-21) | RESOLVED 2026-12-21: `data.cc` `change_dataitem` with fewer than 4 values (name, index, number, operat) read `[1]` past the record; now `db_error(CHANGE_DATAITEM)`, test `change_dataitem_short_record_error1` |
| C219 | C209 T15 probe (2026-12-21) | RESOLVED 2026-12-21: `print_g6.cc` `print_gid_6` wrote the mesh only for element groups 0..`max_group`, the highest ELEMENT index with an `element_group` record, so an element of a higher group number (element 5, group 7) was missing from the `.flavia.msh` without a message (its results were in the `.flavia.res`); every group number is now written, as the Professional 02-08-2026; test `print_gid_element_group_high1` | closed | - |
| C218 | C209 Professional-corpus A/B (2026-12-21) | RESOLVED 2026-12-21: `print_db.cc` printed every negative integer as `-<db_name>`; `node_node` stores an indirect neighbour as `-node`, and a node number past the name table (`MDAT`) read past `name[]`: garbage text (`foundation_consolidation_settlement`, different on each run) or a segmentation fault (nodes above 100000). `db_name()` returns an empty name past the table and `db_name_known()` lets the printer write such values as numbers; test `node_node_print_high_numbers1`, `db_api_test` | closed | - |
| C214 | C209 T5 baseline (2026-12-21) | RESOLVED 2026-12-21: `geometry()` brick test looped over MDIM with only ndim coordinates read; in 2D `coord[2]` was a stale stack value (`creset_geom` flipped); `coord` zeroed |
| C222 | B7 probe (2026-12-22) | CLOSED 2026-12-22: `mesh -follow_material` gap in `cylinder_buckle` (velx 0.87 % at dt 0.1, 0.08 % at dt 0.025) = deliberate divergence F3-INSTEP (class A, end-of-step vs start-of-step geometry) | LOW | medium |
| C221 | B2 probe (2026-12-22) | RESOLVED 2026-12-22: rigid wall without `slide_stiffness` kept (class C); slide springs on a mesh without displacement dofs act on `node_slide_displacement` (= Professional); Professional step-1 yield class D | LOW | cheap |
| C220 | C213 Professional probe (2026-12-21) | DECIDED 2026-12-21 (class D, GNU keeps the manual): the Professional accepts `post_node -moment` only on `-geometry_circle` / `-geometry_point` and its value is not the moment around the origin of its manual (GNU); moment around another point = M_O - r_P x R |
| C213 | C209 T3 verifier (2026-12-21) | RESOLVED 2026-12-21: `post_node -node_rhside -moment` reads the forces at the principal index `vel_indx/nder` (wrong slots with derivatives) and stops with an input error without `materi_velocity` (read `work[-1]`); tests `post_node_moment_derivatives1`, `post_node_moment_no_velocity_error1` |
| C212 | C163-NODE-MESH-MIXED triage (2026-12-20) | CLOSED 2026-12-20, class D C212-FIRST-STEP-CONVECTION: the Professional applies no material convection in the first step of a run (1D condif, 1 step: 0.75 / 0.5 / 0.25 against 0.786 / 0.550 / 0.289); equal from the second step | LOW | small |
| C211 | HSHIS-SHARED-NODE verifier (2026-12-19) | RESOLVED 2026-12-20: after `control_restart` the rebuilt elastic element took the shared node's hshis increment as its own; `elem.cc` starts hshis at the step-start value; shared node = mean (test `hardsoil_restart_shared_node1`) | LOW | small |
| C208 | E50/Eur study (2026-12-18) | RESOLVED 2026-12-19: the E50/Eur switch took Eur in loading steps (Newton-iterate scatter) in both programs; GNU band 1e-3, history from the returned stress; Professional step-size dependent (class D HARDSOIL-EUR-SWITCH-NOISE) | LOW | medium |
| C207 | HSHIS-NON-HARDSOIL probe (2026-12-18) | RESOLVED 2026-12-19: Mohr-Coulomb failure at qf, q = sig1 - sig3 and Rowe dilatancy from psi in the hardsoil law (= Professional); the rest of the gap is HARDSOIL-STIFF-BASE (class D); hex8 residual was lateral tension (class D HARDSOIL-TENSION), true triaxial = Professional | MEDIUM | medium |
| C206 | C204 verifier (2026-12-17) | RESOLVED 2026-12-17: Mohr-Coulomb and tension returns in plane stress with the condensed stiffness (class D MEMBRANE-CORNER) | closed | - |
| C205 | C204 study (2026-12-17) | RESOLVED 2026-12-17: corner of Drucker-Prager with Mohr-Coulomb or the tension law, implicit (class D DRUCKPRAG-CORNER) | closed | - |
| C204 | C201 note (2026-12-17) | RESOLVED 2026-12-17: return of Drucker-Prager to its tensile apex, analytic (class D DRUCKPRAG-APEX) | closed | - |
| C203 | C200 verifier (2026-12-17) | CLOSED 2026-12-19, known limitation: corners with Lade elasticity depend on round-off; every point off the surface gets the C187 warning, the silent nodal overshoot is extrapolation; implicit corner return not implemented (owner) (compressibility resolved with C205) | LOW | medium |
| C202 | slow-model check of C199 (2026-12-16) | CLOSED 2026-12-17, no defect: `dam_building` misses its target (-101.018 against -177 +/- 30) in the Professional too, same value | closed | - |
| C201 | C199 verifier (2026-12-16) | RESOLVED 2026-12-17 with C200: false iteration-cap warning at equal principal stresses (precision of `matrix_eigenvalues`) | closed | - |
| C200 | C199 verifier (2026-12-16) | RESOLVED 2026-12-17: corners of `group_materi_plasti_tension`, alone and with Mohr-Coulomb, analytic (class D TENSION-CORNER) | closed | - |
| C199 | owner request (2026-12-16) | RESOLVED 2026-12-16: edge and apex return of the hardening-softening Mohr-Coulomb law, analytic (class D MC-HS-EDGE-APEX) | closed | - |
| C188 | C186 scale probe (2026-12-14) | RESOLVED 2026-12-16: apex return of the classic Mohr-Coulomb law, analytic apex for every step count and scale (class D MC-APEX-RETURN) | closed | - |
| C185 | owner probe (2026-12-14) | RESOLVED 2026-12-14 (`7f0c957`) for linear elasticity: classic Mohr-Coulomb edge (sigma2 = sigma3) return with two planes (Koiter), triaxial = analytic = Professional for any step count when the trial is exactly on the edge; near-edge trials whose one-plane return overshoots the edge resolved the same day (= analytic, class D MC-NEAR-EDGE-PRO), the outer near-edge zone open; not inherited (the law was added in `b315ade`); Lade coarse-step residual class B MC-EDGE-RETURN | HIGH | medium |
| C180 | B6 probes (2026-12-10) | RESOLVED 2026-12-10: a `control_repeat` re-entry of a `control_timestep` index starts from zero velocities (= Professional) | LOW | small |
| C183 | C164 probes (2026-12-11) | RESOLVED 2026-12-11: GNU visco return converged on lambda = rate(f) (Macaulay rate, Illinois, cap 30); the Professional is not converged for E eta dt > ~1, class D C183-VISCO-RETURN | LOW | medium |
| C182 | B6 probes (2026-12-11) | RESOLVED 2026-12-11: reported node_rhside of the incrementally recovered materi dofs = absolute numerator, node_dof x the stress-recovery denominator (= Professional) | LOW | small to medium |
| C184 | C182 probes (2026-12-11) | RESOLVED 2026-12-12: `node_lhside` printed (= Professional: 0 velocity, element count recovered dofs) | LOW | small |
| C181 | B6 probes (2026-12-10) | RESOLVED 2026-12-11 (1e-2 for von Mises only): flow-rule derivative step `EPS_SIG` 1e-2 in the Professional (1e-5 GNU) | LOW | medium |
| C179 | C162 probes (2026-12-10) | RESOLVED 2026-12-10: gravity on a `node_mass` added as an external load, node mass inertia only with the inertia applied, no `node_mass` fill of `node_inertia` (= Professional, probes c179 s1-s3) | LOW | small |
| C177 | C97 bisection (2026-12-10) | Groundflow column (8 quad4, `group_materi_density_groundflow`, pressure reset constant, elastic, `linear_calculation_apply -yes`, probe c97b/min m14): node stresses equal to the Professional but one element (y = 2..3) gets an extra vertical strain, top disy -1.9085e-2 GNU vs -1.9046e-2 Professional (offset -3.85e-5 from node 8 up, independent of the phreatic level and of the stress resets). — RESOLVED 2026-12-10: the pore pressure is now capped per node and interpolated (= Professional, coupled and static level); tutorial_4 / tutorial_3 unchanged | LOW | medium |
| C124 | F5 T4 U4 | `element_delete_factor` not printed in the GNU `.dbs` (Professional prints it) — RESOLVED 2026-11-27 (with `element_rhside_delete`) | LOW | small |
| C145 | C124 probes | RESOLVED 2026-12-04 (= Professional). Stiffless dof diagonal = dt with the Professional's iteration rules; released load frozen at the old state; default iterations 3 with control_mesh_delete_geometry | LOW | medium |
| C146 | C124 probes | RESOLVED 2026-12-03 (= Professional). `control_print_database -separate_index / -separate_sequential` write `tn.tmp` in the GNU (Professional `<base>_0.dbs`, `<base>_0000.dbs` per step) | LOW | small |
| C123 | F5 T4 U4 | default of `control_mesh_delete_geometry_projection_type`: manual 6.166 filled vs 6.173 `-project_exact`; Professional edge only — decided 2026-11-08: filled 6.166 default kept | LOW | — |
| C122 | F5 T4 U3 | `-time_current` dependency at the end of the step (GNU) vs the middle of the step (Professional); Professional total-linear stress summed per step — decided 2026-11-08: class D, GNU kept | LOW | — |
| C121 | T3 verifier | CLOSED 2026-12-09: `hypo10` disx 9.8196e-08 against 9.8405e-08, the class D row ISA-EACC-RATE | LOW | — |
| C120 | F5 T3 E3 | `hyhis3` of the Niemunis visco law (stiffness measure) differs from the Professional — RESOLVED 2026-12-01 | LOW | small |
| C119 | F5 T3 E2 | plain di Prisco: the Lade dt part resolved (end-of-step modulus, = Professional); the return modulus resolved 2026-12-10 (gap 0.024 -> 0.019); flow step 1e-2 applied 2026-12-13 (gap 0.019 -> 0.0027); RESOLVED 2026-12-13: the elastic trial of the flow direction takes the end-of-step Lade stiffness (= Professional to the return tolerance, about 1e-5) | LOW | done |
| C118 | F5 T3 D3 | `hypo_void_ratio_linear` was an alias of the pressure dependent void ratio correction — RESOLVED 2026-11-07 | MEDIUM | small |
| C117 | F5 T3 D2x | exponential visco-plasticity without an active limit differs from the Professional (fixed point overshoots) — CLOSED 2026-12-06 (small steps = Professional `08d913b`; large-step residual class D, `ee07f89`) | closed | - |
| C114 | F5 T3 C2 | wall friction reduction: cohesion not reduced; direct paths ignore / default 1 the factor (manual and Professional: 2/3 on phi, phi_flow, c) — RESOLVED 2026-11-06 | LOW | small |
| C113 | F5 T3 C1 | materi_plasti_hypo_substepping -no ignored by the Masin routes — RESOLVED 2026-12-13 (Masin through the Professional hypo_law scheme) | closed | - |
| C112 | F5 T3 B | materi_plasti_maximum_iterations default 20000 in the manual, GNU MAX_ITER 1000 — RESOLVED 2026-11-06 (20000, owner) | LOW | small |
| C111 | F5 T2 V9 | post_point_eps_iso / post_point_node_type -node have no effect in the Professional; GNU follows the manual — DECIDED 2026-11-05 (class A, owner) | LOW | small |
| C110 | F5 T2 V9 | post_node_rhside_fixed/_free: GNU largest absolute value, manual and Professional the sum (ratio differs) — RESOLVED 2026-11-05 (sums, Professional ratio rule) | LOW | small (large blast radius) |
| C109 | F5 T2 V8 | Generic post_calcul item names (`aept`) differ from the Professional post_calcul_label (`a_ept`); GNU follows the manual example — RESOLVED 2026-11-25 (= Professional, K12) | LOW | small |
| C108 | F5 T2 C107 probes | V7 per-model dof labels and total strain kappa measures differ from the Professional (the V7 "adds no dof" claim was wrong) — RESOLVED 2026-11-04 | LOW | medium |
| C64 | — | quad4 per-element nodal recovery of the Professional — resolved 2026-10-12 (F4 T6f K21: physical linear fit, 1-point value, on-axis rule) | closed | - |
| C70 | — | 3x3 quad9 / hex8 / hex27 / tet10 / prism6 recovery in physical coordinates — resolved 2026-10-13 (F4 T6f C70) | closed | - |
| C71 | sfnet | `tube1` (`-lobatto` + axisymmetric) NaN — resolved 2026-10-13 (F4 T6f C71: on-axis Lobatto element integrated with Gauss = Pro) | closed | - |
| C79 | sfnet | Lobatto nodal recovery volume weighted (`tube1` r=1.25 column) — resolved 2026-10-13 (F4 T6f C79: point value / corner fit, arithmetic mean = Pro; `msf_element_rule()` on-axis switch) | closed | - |
| C80 | — | `group_integration_method -reduced` refused by the GNU — resolved 2026-10-16 (F4 T6f C80: Pro rule, linear-fit recovery; default factor 10 = manual, class A) | — | — |
| C80.1 | — | selective / B-bar integration, explicit opt-in GNU extension — resolved 2026-10-16 (F4 T6f C80.1: `-volumetric` of `group_element_selective_reduced_integration`; C80.2 added `-lambda` and removed `-both`) | — | — |
| C72 | — | convected (Eulerian) stress: nodal output resolved 2026-10-13 (`c1a1ae9`, absolute recovery = Pro); neither code convects the IP state; remaining Pro-side residuals: Stokes gap, `cd_method` rotation sweep (the `validation_1` drift C72-V1 is class D, decided 2026-10-18) — CLOSED 2026-11-25 (residuals class D) | LOW | medium |
| C73 | — | RESOLVED 2026-12-19: `convection_intpnt_apply -yes` (opt-in GNU extension, class C) convects the integration-point state on a mesh fixed in space; every continuum element (tria / tet / prism added 2026-12-19) and the side records | LOW | large |
| C74 | — | `validation_1` prints "Bi-CG iteration broke down" about 600 times — resolved 2026-10-13 (F4 T6f C74: one warning per LU-rescued solve; solver part -> C77) | closed | - |
| C77 | — | Bi-CG absolute breakdown test and convergence floor — resolved 2026-10-15 (F4 T6f C77: relative stop, relative breakdown, guarded SuperLU / band LU retry; BiCGStab choice pending) | closed | - |
| C81 | — | ILU / AMG preconditioning of the iterative solver (F6 profiling, owner 2026-10-15) — RESOLVED 2026-12-08 (`4bfed10`: opt-in `-matrix_amgcl`, AMGCL BiCGStab with smoothed aggregation AMG, Bi-CG fallback) | closed | - |
| C75 | — | `prism6` integration points: Professional triangle corners, GNU interior (2/3,1/6,1/6) points — decided 2026-10-13: deliberate divergence (GNU half the bending error) | closed | - |
| C76 | — | `prism6` `group_integration_points -minimal` ignored — resolved 2026-10-16 (`dc4a59a`: Professional 2-point rule, `sum h sig / sum h` recovery) | closed | - |
| C78 | — | `post_point` in curved quad9 / hex27: Professional corner-node (sub-parametric) location, GNU isoparametric — decided 2026-10-13: deliberate divergence (class A) | closed | - |
| C65 | — | Professional `post_point_dof` at a node differs from its own `node_dof` — decided 2026-11-25 (class A DIVERGENCES PPD, owner, `2ce5879`) | closed | - |
| C66 | — | tria6 integration rule — resolved 2026-10-16 (F4 T6f C66 phase 2, `175faf1`: manual 7 / 4 points, linear-fit recovery = Pro, axisymmetric accepted; HRZ lumping, class A TRIA6-HRZ) | closed | - |
| C84 | — | `post_element_force` 2D/3D on tria/tet/prism elements, 2D record 7 vs 6 values and NaN — resolved 2026-10-17 (F4 T6f C84, `f2ae525`: pol() integration, 6-value 2D record, 3-value 2D result, axisymmetric ring forces; non-continuum elements refused, DIVERGENCES C84-REFUSE) | closed | - |
| C85 | — | tria6 h-weighted lumped terms (groundflow velocity, condif absorption) — resolved 2026-10-17 (F4 T6f C85: HRZ weight, TRIA6-HRZ) | closed | - |
| C86 | Pro `other` probe | `post_element_force` with a truss in the selection — resolved 2026-10-19 (F4 T6f C86: trusses and springs included = Professional; beams/contact springs/interfaces still refused, C84-REFUSE) | closed | - |
| C82 | — | `prism15` `-minimal`: Professional 8 points with an indefinite stiffness, GNU 21 — decided 2026-10-16: deliberate divergence (class A) | closed | - |
| C83 | — | tria3/tet10 `-maximal` manual point counts (4/10) vs both codes (3/5) — decided 2026-10-16: deliberate divergence from the manual (class A); axisymmetric tria3 `-maximal` resolved 2026-10-16 (`72f78bd`: 3 nodal points, 1 on the axis, = Professional) | closed | - |
| C67 | — | nodal recovery of the unmeasured element rules — resolved 2026-10-16 (`d875874` bars/quad16, `dc4a59a` tet4 `-maximal`, prism15, prism6 `-minimal`) | closed | - |
| C68 | — | other integration-point state variables (kapsh, cap1pc, rho, damage, Maxwell msig) read back from the nodes — resolved 2026-10-12 (F4 T6f, `70235c6`) | MEDIUM | cheap/medium |
| C68a | — | Professional Maxwell chain differs from the analytic relaxation even homogeneous (msig -23.81 vs -20.25) — decided 2026-10-18: class D, Professional-suspect (guard `maxwell_relaxation_analytic1`) | closed | - |
| C68b | — | cap1 model: Professional c1his -17 vs GNU pc 108, reactions 6x — decided 2026-11-28: class D, Professional hardening lags one step (guards `cap1_c1his_analytic1`, `cap1_c1his_negative1`); name/sign = Professional `c1his` | closed | - |
| C68c | — | Mohr-Coulomb hardening-softening on kappa_shear 1.2x off the Professional (homogeneous) — RESOLVED 2026-11-28 (flow direction at the end kapsh = Professional; the default-iteration gap is C151) | LOW | medium |
| C68d | — | `materi.cc` old rho/epi/epp read with the Maxwell loop index (two or more chains) — resolved 2026-10-12 (F4 T6f, `2327083`) | LOW | cheap |
| C69 | — | plane-stress membrane: yy/zz split of the plastic strain first order in dt — CLOSED 2026-12-12 (= Professional, test membrane_epp_split1) | LOW | medium |
| C223 | wave 7 A tester | `element_volume_set()` 2D area reads the context via `triangle_area()` (`math.cc`) | LOW | cheap |
| C224 | wave 6 A tester F7 | caller data lock host contract in embedded runs, revisit in M19 | LOW | medium |
| C225 | wave 7 C tester | `make asan` overwrites `ASAN_OPTIONS` (`makefile:261-266`) | LOW | cheap |
| C226 | T8 review | parser modernization: `char[]` token buffers and word tables in `input.cc` | LOW | large |
| C227 | T8 review | remaining global state: 9 `thread_local` scratch, `step_first_of_control`, `delete_capture_iteration` | LOW | medium |
| C228 | wave 11 D | `strain_settlement_creep()` (`materi.cc:1991`) adds the vertical creep increment twice in 3D and the lateral increment to yy in 2D: settlement doubled — resolved 2026-12-26 (`bc05ae4e`, merge `64b1467c`; guards `strain_settle_3d`, `strain_settle_lat2d`) | closed | - |
| C229 | wave 11 D | `materi_history_variables` dofs grow every step with the default `global_element_dof_apply -yes` (hisv0 80 instead of 5 after five steps) — resolved 2026-12-26 (`baeaae2c`, merge `171e49f8`: new_hisv starts from the point value, read slot i*nder; guards `hisv_keep_yes`, `hisv_keep_no`) | closed | - |
| C230 | wave 11 D | one-dimensional `-bar2` run crashes (rc 139) with `delete_time` 0; rc 0 with 0.1 — resolved 2026-12-26 (`16b4b656`+`9c72c739`, merge `e4554e5f`): root cause, `failure()` carried the criterion of the previous element to groups without a failure record, `delete_time` 0 stored a 0/0 factor, and an empty mesh left the element matrix records without storage; guards `failure_group_reset`, `failure_delete0_1d`, `failure_delete_all_1d` | closed | - |
| C231 | wave 11 A | `mesh_activate_gravity_vertical()` (`mesh.cc:1576`) reads coordinate index 1 in a one-dimensional model — resolved 2026-12-26 (`1fef42ea`, merge `3911b0d0`; guard `mesh_act_grav_1d`) | closed | - |

Recount of the summary table on 2026-12-08 (C119 resolved 2026-12-13, elastic trial with the end-of-step Lade stiffness; C113 resolved 2026-12-13, Masin through the Professional scheme; C115 resolved 2026-12-13, Professional hypo step doubling; C119 narrowed 2026-12-13, flow step 1e-2; C69 closed 2026-12-12, = Professional; C25 resolved 2026-12-12; C164 resolved 2026-12-12; C184 resolved 2026-12-12; C182 resolved and C184 added 2026-12-11; C183 resolved 2026-12-11, class D; C183 added 2026-12-11, C164 fn order fixed; B6 closed 2026-12-11, C182 added; B8 decided 2026-12-11, not built; C181 resolved 2026-12-11 after a class B deferral the same day; C180 added and resolved, C181 added 2026-12-10; B4 resolved 2026-12-10; C119 deferred 2026-12-10, class B; C179 resolved 2026-12-10; C162 resolved and C179 added 2026-12-10; active list re-synced with the item statuses 2026-12-10: C121, C130, C131, C133, C143, C160, C168 and C169 were already closed; C115 deferred 2026-12-10, class B; C97 resolved 2026-12-10, C177 and C178 added and resolved the same day; C143 decided 2026-12-09, class D; C169 closed 2026-12-09, = Professional; C160 closed 2026-12-09, = Professional; C121 closed 2026-12-09, class D ISA-EACC-RATE; C130 resolved 2026-12-09; C115 narrowed 2026-12-09: detection and factors done; C133 narrowed 2026-12-09: face loads done; C168 narrowed 2026-12-09; C164 narrowed 2026-12-09; C162 narrowed 2026-12-09; C131 narrowed 2026-12-09: element_normal done; after C157 closed, `b75e530` / `c6cf9b9`, the bookkeeping sync of the table with the item sections, and C160-C171 filed for pending work found in the manuals and task logs): four items are open (C96 closed = Professional and B1 resolved the same day, C172 and C173 added by B1 and closed the same day, C106, C137, C138, C155, C158, C163, C165, C166, C167 and C171 resolved; round 7: C91, C150, C95 and C139 resolved, C174 and C175 added, C175 resolved, C161 closed, C170 and C174 resolved, C125 and C159 closed), all LOW. None is active; four are deferred: C73 (optional improvement, owner decision), C113 (class B), C115 (hypo wall gap, class B, 2026-12-10) and C119 (flow-step residual, class B, narrowed 2026-12-13; resolved 2026-12-13). Ten more rows are stale or malformed sfnet corpus targets with no GNU change pending (B2, B3, B5, B7, B9, B10, B11, B13, B14, C1); every other row is resolved, closed or decided (class A / D). Sixty-seven items remained open (C126 resolved 2026-11-13, F5 T4 U9f). Sixty-eight items remained open (C134 decided 2026-11-11). Sixty-nine items remained open (F5 T4 U9d added C134, C135 and C136). Sixty-six items remained open (F5 T4 U9c widened C133 to the prism12, no new item). Sixty-six items remained open (C132 decided 2026-11-10). Sixty-seven items remained open (F5 T4 U9b added C132 and C133). Sixty-five items remained open (F5 T4 U9a added C131). Sixty-four items remained open (F5 T4 U8 added C130). Sixty-three items remained open (F5 T4 U7 added C128 and C129). Sixty-one items remained open (F5 T4 U6 added C127). Sixty items remained open (F5 T4 U5c added C126). Fifty-nine items remained open (F5 T4 U5a added C125; C50 stays open for the interface side order only). Fifty-eight items remained open (C123 decided 2026-11-08). Fifty-nine items remained open (C122 decided 2026-11-08, class D). Sixty items remained open (F5 T4 U4 added C123 and C124, 2026-11-08). Fifty-eight items remained open (F5 T4 U3 added C122, 2026-11-08). Fifty-seven items remained open (the T3 verifier added C121, 2026-11-07). Fifty-six items remained open (F5 T3 E3 added C120, 2026-11-07). Fifty-five items remained open (F5 T3 E2 added C119, 2026-11-07). Fifty-four items remained open (F5 T3 D3 added and resolved C118, 2026-11-07). Fifty-four items remained open (F5 T3 D2x added C117, 2026-11-07). Fifty-three items remained open (F5 T3 D2 added C116, 2026-11-06). Fifty-two items remained open (C115 added by the C114 verifier, 2026-11-06). Fifty-one items remained open (C114 resolved, 2026-11-06). Fifty-two items remained open (F5 T3 C2 added C114, 2026-11-06). Fifty-one items remained open (F5 T3 C1 added C113, deferred as class B, 2026-11-06). Fifty items remained open (C112 resolved, 2026-11-06). Fifty-one items remained open (F5 T3 B added C112, 2026-11-06). Fifty items remained open (C110 and C63 resolved, 2026-11-05). Fifty-two items remained open (C111 decided as a class A divergence, owner 2026-11-05). Fifty-three items remained open (F5 T2 V9 added C110 and C111, 2026-11-04). Fifty-one items remained open (F5 T2 V8 added C109, decided the same day as a class A divergence, owner 2026-11-04). Fifty-one items remained open (C107 and C108 resolved, 2026-11-04). Fifty-two items remained open (F5 T2 V7 added C107, 2026-11-03). Fifty-one items remained open (C100 and C101 resolved, C106 added, 2026-11-03). Fifty-two items remained open (F5 T2 V5b, 2026-11-03, added C100-C105, all LOW and active; the earlier recount follows). Forty-six items remained open (recount of the summary table, 2026-11-02, after C60, C86, C88 and C87 resolved, C89 added and deferred, C90 and C91 added, C92 added and deferred, C93 added, C94 added and deferred, C95, C96 and C97 added, C98 and C99 added and resolved, C37 resolved): one MEDIUM (B1) and forty-five LOW. Thirty-four are active (the sfnet input items B1-B11, B13, B14; C1, C2, C14, C26, C27, C29, C38, C39, C40, C41, C46, C50, C72, C73, C81, C90, C91, C93, C95, C96 and C97; C14, C39, C41, C46 and C72 count because of their open residuals) and twelve are deferred as class B (C22, C25 rest, C58 rest, C61, C63, C65, C68b, C68c, C69, C89, C92, C94). The twelve class A deliberate divergences of the table (C7, C9, C10, C13, C15, C21, C30, C34, C36, C75, C78, C82) are decided, not open; C68a is decided as class D (Professional-suspect, owner 2026-10-18), not open, and so is the C72 residual C72-V1 (C72 stays open for its Stokes and `cd_method` residuals); fifty-two items are resolved or closed. The earlier running count (45 after C84) also counted decided and closed items; the F4 T6f LOW queue resolved C54 and C62, closed C12, partly resolved C25 and C58, re-scoped C60, deferred nine items and added C86. History of the earlier counts: C23 and C24 resolved 2026-10-05; C25, C26, C27 and B10 added; F1 T3 / K04 2026-10-06 added B11, C28-C32; F1 T6 resolved C28, added and resolved B12; F2 T1 added C36; F2 T2 added C37, C38, C39; F2 T3 resolved C5 and added C40; F3 T2 resolved C8, C18, C19, C20 and added B13, C41; F4 T2 fixed the C41 tie and left a residual; F4 T3 resolved C33; F4 T4 closed C32, added C42 and resolved C31; F4 T7-T8 added C43-C46; F4 T9 resolved the C43 solver speed, decided C46b/C46e and added C47, C48, C49; F4 T10 resolved C48 and added C50; F4 T5 added C52, C53 and resolved C51; F4 T13 resolved C49 and added C54-C56; F4 T12 resolved C47 and added C57; F4 T6a resolved C6, C55, C56 and the C3 sign, the C3 square-face tie becoming a deliberate divergence (owner 2026-10-11), and added B14; F4 T6c fixed the `control_restart` integration-point reset and added C58; F4 T6d resolved C11 and C59, fixed the interface history and resolved C52, and added B15, C60 and C61; B15 resolved the same day; F4 T6e resolved C53 and added C62 and C63; F4 T6f added C64-C68 and C69, and closed the K15 `mmc_tension` vertex sigzz/eppzz and `validation_3` eptzz items as deliberate divergences MC-VERTEX-ZZ / MEMBRANE-EPTZZ, owner 2026-10-12; F4 T6f resolved C68 and added C68a-C68d; C68d resolved the same day; F4 T6f closed C7 (Mazars equivalent strain, with C7b) and the AUDIT K14b `hypo3` sigxx reversal as deliberate divergences C7 / K14b, owner 2026-10-12; the `hypo3` hyhis slot residual stays open under AUDIT K14; F4 T6f K21 WU2 widened C72 with the Stokes-flow residual and closed its `cmat_gate` rewrite, no new item; F4 T6f C72 resolved the convected nodal stress output (C72 stays open for the Professional-side residuals) and added C73 and C74; F4 T6f C70 resolved C70 and added C75; F4 T6f C75 closed C75 as a deliberate divergence, owner 2026-10-13, and added C76; F4 T6f C74 resolved C74 and added C77; F4 T6f C57 resolved C57 and added C78, decided the same day as a deliberate divergence, owner 2026-10-13; F4 T6f C71 resolved C71 and added C79; F4 T6f C79 resolved C79 and added C80; F4 T6f C77 resolved C77 and added C81 (F6); F4 T6f C80 resolved C80 and added C80.1; F4 T6f C80.1 resolved C80.1; F4 T6f C80.2 extended C80.1 with `-lambda`, no new item; F4 T6f C67 resolved the bar and quad16 rules and narrowed C67, no new item; F4 T6f C67 remainder + C76 resolved C67 and C76, re-scoped C66 and added C82 and C83; F4 T6f C82 + C83 decided C82 and C83 part 1 as deliberate divergences (owner 2026-10-16) and resolved C83 part 2; F4 T6f C66 measured the Professional tria6 lumping and added C84; F4 T6f C66 phase 2 resolved C66 (lumping class A TRIA6-HRZ, owner 2026-10-16) and added C85; F4 T6f C85 resolved C85; F4 T6f C84 resolved C84 (the unmeasured Professional handling of non-continuum elements is the DIVERGENCES class B row C84-REFUSE); F4 T6f C60 resolved C60 (owner 2026-10-19: geometric interface orientation) and added C87; F4 T6f C86 resolved C86 for trusses and springs (beams, contact springs and interfaces stay in C84-REFUSE) and added C88; F4 T6f C88 resolved C88; F4 T6f C87 resolved C87 and added C89; C89 deferred as class B at the T6f closure, owner 2026-11-01; F5 W1 U3 added C90 and C91; F5 W1 U2 added and deferred C92 and added C93; F5 W1 U4 added and deferred C94; F5 W1 U6 added C95, C96 and C97; F5 W2 V2 added C98 and C99; C98 and C99 resolved the same day (owner: follow the Professional); F5 T2 V4d resolved C37 (owner: native 3D beam). No open issue is CRITICAL or
HIGH. The validation-suite corpus has no open failure — its 233 real tests
pass (`materi_direct_mc` input corrected, C17 resolved). Every remaining failure is a stale or malformed test, an out-of-scope model
or infrastructure limit, a narrow post-processing divergence, a corpus-coverage
gap, or a performance cost. The source defects found during the cycle were fixed
and validated against the corpora. The remaining post-convergence improvements
(items b–f7) are proposals in `IMPROVEMENT-ANALYSIS.md`; item (a), the post-solve
stress pass hoist, is the only one already implemented.
