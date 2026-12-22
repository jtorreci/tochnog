# Plan: optimized solver libraries + Tochnog Professional features

Date: 2026-08-02
Branch: documentation-improvement

## 1. Equation-solver libraries

### Current status (verified)

The binary links against:
- system `liblapack.so.3` / `libblas.so.3` → point to **OpenBLAS 0.3.26** (via alternatives)
- local **SuperLU 4.3**: `external-downloads/superlu-4.3/lib/libsuperlu_4.3.a`

Solvers implemented in the code (`so.cc`, `so_bicg.cc`, `so_suplu.c`):

| Solver | Code | Status |
|---|---|---|
| `-matrix_iterative_bicg` | `so_bicg.cc` | OK (default) |
| `-matrix_lapack` (band) | `so.cc` | OK, uses LAPACK |
| `-matrix_superlu` (direct) | `so_suplu.c` | OK, SuperLU 4.3 |
| `-matrix_superlu_dist` | `so_suplu.c` | Compiles, requires MPI+SuperLU_DIST |
| `-matrix_superlu_mt` | `so_suplu.c` | Compiles, requires SuperLU_MT |
| `-matrix_iterative_petsc` | `so.cc` | Does NOT compile (PETSC_USE=0, not installed) |

### System findings

- **OpenBLAS 0.3.26** already active (system LAPACK/BLAS).
- **SuperLU 6.0.1** available in apt (`libsuperlu-dev`) and on GitHub — **drop-in compatible** API with the 4.3 used by `so_suplu.c`.
- **SuperLU_DIST 8.2** installed but with a different API (requires rewriting `so_suplu.c`).
- **MUMPS 5.6** installed with dev headers — no integration in the code.
- **ScaLAPACK 2.2, CombBLAS 2.0** present, unused.
- **PETSc**: NOT installed; the code supports it but it is disabled.

### Action taken

- Updated `scripts/build_safe.sh` to auto-detect SuperLU (system → local 6.0.1 → 4.3).
- Added `so_suplu.o` rule to the makefile (it was previously compiled by hand).
- Added `scripts/install_solvers.sh` (requires sudo) to install `libsuperlu-dev` (SuperLU 6) and OpenBLAS.
- Compiled SuperLU 6.0.1 locally and **verified**: all reference tests pass
  (hypo1-4, examp7/15, refine4, ho_othr2, examp22, truss1, elasti1, spring1, wave1).
- `examp9` fails identically (bad_alloc) with SuperLU 4.3 and 6.0.1 → test problem (memory limit), not a library problem.

### Recommended next step

Run `sudo ./scripts/install_solvers.sh` to install system SuperLU 6 (cleaner than the local one).
Optional future work: integrate MUMPS 5.6 or SuperLU_DIST 8 (both more modern, require adapting `so_suplu.c`).

---

## 2. Missing Tochnog Professional features

Source: official tochnogprofessional.nl changelog (web.archive.org snapshot 20240114), verified against `database.cc`.

### Legend
- **MISSING** = the keyword does not exist in the implementation.
- Difficulty ~ area of code where it would go (estimated).

### 2.1 Material models (highest difficulty)

| Feature | Keyword | Area |
|---|---|---|
| Masin hypoplasticity with OCR | `group_materi_plasti_hypo_masin` | `plasti.cc`, similar to hypo_wolfersdorff |
| Vertical-stress-dependent permeability | `group_groundflow_permeability_vertical_stress` | `groundda.cc` / flow |
| Direct tension on a normal plane | `group_materi_plasti_tension_direct_normal` (+ `_automatic`, `_visco`, `_wall`) | `stress.cc` (`materi_direct_cutoff`) — **DONE 2026-08-17** |
| Mohr-Coul on a normal plane | `group_materi_plasti_mohr_coul_direct_normal` (+ `_automatic`, `_visco`, `_wall`) | `stress.cc` (`materi_direct_cutoff`) — **DONE 2026-08-17** |
| Interface gap | `group_interface_gap` (default change) | `interface` / `contact.cc` |

### 2.2 Control commands (medium difficulty)

| Feature | Keyword | Area |
|---|---|---|
| Dof value reset | `control_reset_value_dof` | `data.cc` / `top.cc` |
| Mesh movement | `control_mesh_move` | `mesh.cc` / `adjust.cc` |
| Change coordinates | `control_mesh_switch` | `mesh.cc` |
| Generate interface by geometry (2d/3d) | `control_mesh_generate_interface_geometry` | `generate.cc` |
| Force limit through velocity reduction | `bounda_time_until_*` | `bounda.cc` |
| Periodic bounda_time activation | `bounda_time_on_off` | `bounda.cc` |
| Multiplier factor in prints | `control_print_history_factor`, `control_print_data_versus_data_factor` | `print*.cc` |
| Smoothed history print | `control_print_history_smooth` | `print_hi.cc` |
| Relative material displacement | `materi_displacement_relative` (i.c.w. `materi_velocity_integrated`) | `dof.cc` / `top.cc` / `data.cc` — **DONE 2026-08-17** |
| Apply/no-apply of change_dataitem | `change_dataitem_apply` | `change.cc` |
| Data-use check | `check_used` | `check.cc` |
| Maximum plastic iterations | `materi_plasti_maximum_iterations` | `plasti.cc` |
| Pore-pressure factor | `groundflow_pressure_factor` | `groundda.cc` |

### 2.3 Post-processing and utilities (low-medium difficulty)

| Feature | Keyword | Area |
|---|---|---|
| Follow a material particle | `post_point_move` | `print*.cc` |
| Point force in space | `force_point` | `force.cc` |
| Settlement diagram with stresses | `strain_settlement_diagram*` (+ `strain_settlement_parameters`, `mesh_activate_gravity_time`) | `materi.cc` / `mesh.cc` — **DONE 2026-08-18** |
| Parabolic edge factor | `bounda_factor_parabolic_x` | `bounda.cc` |
| Axisymmetric slide | `slide_axisymmetric` | `slide.cc` — **DONE 2026-08-18** (scales `2*pi*r`) |
| Multilinear edge force | `force_edge_multi_linear_factor_x` | `force.cc` |

### 2.4 Bug fixes also missing from our copy

| Bug (changelog) | Does the feature exist? |
|---|---|
| `control_reset_dof*` i.c.w. `geometry_method -any` | MISSING (we have `control_unknown_reset`, which is different) |
| `print_group_data` incorrect values | MISSING (`print_group_data` does not exist) |
| `control_print_gid_smooth_dof` with a changing mesh | MISSING |

---

## 5. Implementation status (updated afternoon of 2026-08-02)

### Implemented and verified (9)
Phase 1: `check_used`, `materi_plasti_maximum_iterations`,
`control_print_history_factor`, `control_print_data_versus_data_factor`,
`force_point`, `post_point_move`.
Phase 2: `control_mesh_switch`, `bounda_time_on_off`, `bounda_time_until_force`.

### Still to implement (20, from the Professional changelog)

**Materials / soil mechanics:**
- `group_materi_plasti_hypo_masin` (+ OCR) — Phase 3
- `group_materi_plasti_tension_direct_normal` (+ `_automatic`)
- `group_materi_plasti_mohr_coul_direct_normal` (+ `_automatic`)
- `group_interface_materi_plasti_tension_direct` (re-introduced)
- `group_groundflow_permeability_vertical_stress`
- `materi_displacement_relative`

**Controls / mesh:**
- `control_mesh_move`
- `control_mesh_generate_interface_geometry` (2d/3d) — **DONE 2026-08-17**
  (`control_mesh_generate_interface` + `_geometry` + `_method` +
  quadratic-face subdivision, session commits)
- `control_reset_value_dof`
- `control_print_history_smooth`
- `change_dataitem_apply`

**Post-processing / utilities:**
- `strain_settlement_diagram*`
- `force_edge_multi_linear_factor_x`
- `bounda_factor_parabolic_x`
- `slide_axisymmetric`
- `print_group_data`
- `bounda_dof ... -geometry_list ... -veln`

### Note on "input"
There is no `input` keyword as a data record in the Professional changelog or the
2011 manual. "input" refers to the **input file** (`tn.dat`) and the
`input_runtime` mechanism (reading records at each step), which is **already implemented** in
`input.cc:1221`. There is no pending "input" feature.

---

## 3. Proposed prioritization

### Phase 1 (fast, high value, ~0.5-2 days each)
1. `check_used` — verification that all input data is used (audit).
2. `materi_plasti_maximum_iterations` — plastic-convergence control.
3. `control_print_history_factor` / `control_print_data_versus_data_factor` — output multipliers.
4. `force_point` — point force away from a node.
5. `post_point_move` — particle tracking.

### Phase 2 (medium, ~2-5 days each)
6. `control_mesh_switch` — axis rotation for meshing. [x]
7. `control_mesh_move` — moves the mesh with a linear displacement. [x]
8. `bounda_time_on_off` / `bounda_time_until_*` — temporal control of boundary conditions. [x]
9. `control_mesh_mirror` — mirrors the mesh. [x]
10. `control_mesh_copy` — copies the mesh with a displacement. [x]
11. `control_mesh_rotate` — rotates 2D→3D. [x] UNBLOCKED (2026-08-04): 3D elements implemented. quad4→hex8, tria3→prism6. With `number_of_integration_points` in initia.
12. `control_mesh_delete_element`, `control_mesh_keep_element`, `control_mesh_keep_element_group`, `control_mesh_change_element_group`. [x]
13. `control_mesh_keep_node`, `control_mesh_rotate_angle` (planar 2D rotation). [x]
14. **3D elements**: TET4/TET10 (already existed), HEX8 (general polynom.cc formula), PRISM6 (implemented 2026-08-04). `control_mesh_rotate` uses these.
15. `control_mesh_extrude` — extrudes 2D→3D by layers (tria3→prism6, quad4→hex8). [x] Implemented 2026-08-04 in `mesh.cc` (mesh_extrude) + `extrude.cc`.
16. `control_mesh_remove` — deletes elements by method (method1: inside other groups). [x] Implemented 2026-08-04 in delete.cc (mesh_remove).
17. `control_mesh_convert` — converts interfaces (requires the "interface" concept, pending).
18. `groundflow_pressure_factor`.

**P2 COMPLETE (2026-08-04)**: switch, move, mirror, copy, delete_element, keep_element, keep_element_group, change_element_group, keep_node, rotate (2D→3D), rotate_angle, extrude, remove. Only `control_mesh_convert` pending (depends on interfaces).

### Phase 3 (high effort, ~1-2 weeks each)
11. `group_materi_plasti_hypo_masin` — Masin hypoplastic model with OCR (reuse the hypo_wolfersdorff structure).
12. `group_groundflow_permeability_vertical_stress`.
13. Integrate MUMPS 5.6 or SuperLU_DIST 8 as a parallel direct solver.

---

## 4. Reliability note

The "manual vs implementation" comparison through text extraction from the docx produces considerable noise
(mathematical variables, split tokens). The reliable source for real features is the **tochnogprofessional.nl
changelog** (archived in `external-downloads/professional/changes-site-archive.txt`),
which lists specific features introduced after the 2014 version. The plan in section 3 is based on that
list, not on the docx.

---

## 6. COMPLETE WORK PLAN (2026-08-03)

### Definitive source
The **2024 Professional manual index (outline)** (419 pages, downloaded from archive.org:
`tochnogprofessional.nl/manuals/user/user.pdf`, text in `external-downloads/professional/UserManual-professional.txt`).
The index is clean: each entry in section 6 "data records" is a real keyword.

### Sizing
- **~719 data-record keywords from the 2024 manual that are not in `database.cc`**.
- Complete inventory: `ProjectDocs/inventario-features-faltantes-2024.txt`.
- Features are implemented 1 at a time: (1) read what it does in the 2024 manual, (2) implement it in the
  code, (3) create a test that verifies it.
- Estimate: ~1-3 features/day depending on complexity → **several months of work** in total.
  Prioritized by practical value.

### Methodology (per feature)
1. Read the 2024 manual section (`/tmp/user_manual.txt` or `UserManual-professional.txt`).
2. Add the keyword to the enum (`tochnog.h` + `tochnog-mod.h`), register it in `database.cc`.
3. Implement the logic in the corresponding file.
4. Create a minimal `.dat` test in `validation-suite/test-2014/` that exercises the feature.
5. Verify: clean build (`./scripts/build_safe.sh --clean`), new test PASS,
   and regression (hypo1-4 + reference tests).

### Priorities

#### P0 — Mesh and file import (high value, your direct need)
- [x] `include filename` — include files in the data part (implemented and verified 2026-08-03).
- [x] `input_gmsh` — import a gmsh mesh (implemented 2026-08-03, reads `tochnog_in.msh` format 2.2, linear/quadratic nodes and elements).
- [x] `input_abaqus` — import an abaqus mesh (implemented 2026-08-03, reads `abaqus.inp` and generates `tochnog_abaqus.dat` for `include`).
- [x] `input_abaqus_continue`, `input_abaqus_name`, `input_abaqus_group`, `input_abaqus_set` — sub-options (implemented 2026-08-03: continue triggers generation, name filters types, group writes material→group_*, set filters elements).
- [ ] `input_abaqus_mesh` — pending sub-option (controls whether timesteps/prints are written).
- [x] `input_feflow_mesh` — import a FEFLOW mesh (implemented 2026-08-03, reads `feflow.fem` ASCII with `coordinates`/`elements` sections).
- [x] `input_feflow_fem` — sub-option (implemented 2026-08-03: -yes uses `.fem`, -no uses `.dac`).
- [ ] `input_feflow_mesh_hydraulic_head` — pending sub-option (requires reading pressure results).

#### P1 — Checks and diagnostics (COMPLETE 2026-08-04)
- [x] `check_target` — suppresses target failure (records a note in tn.log).
- [x] `check_element_node` — detects elements with duplicate nodes.
- [x] `check_nan` — checks for NaN in node_dof at the end of each step.
- [x] `check_solver eps` — warns if solver diagonal terms are < eps.
- [x] `check_element_shape factor` — warns if elements are highly distorted.
- [x] `check_memory` — reports peak RAM usage.
- [x] `check_memory_usage` — stores peak memory in `check_memory_usage_result`.
- [x] `check_data` — verifies database integrity (required items present).
- [x] `check_error` — suppresses error messages (via `pri`).
- [x] `check_warning` — suppresses warning messages (via `pri`).
- [ ] `control_check_data`. — **NOTE 2026-08-12**: verify whether the `check_data` keyword exists; `control_check_data` is not in database.cc.

#### P2 — Mesh control (medium)
- [x] `control_mesh_move`, `control_mesh_mirror`, `control_mesh_copy`,
      `control_mesh_rotate` (+`_angle`), `control_mesh_remove` (+sub-items),
      `control_mesh_keep_element`/`keep_element_group`/`keep_geometry`/`keep_node`,
      `control_mesh_change_element_group`, `control_mesh_delete_element`.
      **NOTE 2026-08-12**: present in database.cc; the exact status
      (implementation and tests) must be verified before marking them
      complete. `control_mesh_duplicate_element_group`,
      `control_mesh_convert*`, `control_mesh_cut_geometry` pending.

#### P3 — Boundary conditions (medium)
- [x] `bounda_constant` — keeps prescribed dofs constant. (2026-08-04)
- [x] `bounda_time_increment` — bounda_time with loads only and a fixed increment. (2026-08-04)
- [x] `bounda_time_offset` — time offset for bounda_time_increment. (2026-08-04)
- [x] `bounda_factor` — linear factor per coordinate (a0+a1x+...). (2026-08-04)
- [x] `bounda_factor_parabolic_x` — quadratic factor in x (a0+a1x+a2x²). (2026-08-04)
- [x] `bounda_found` — print flag (indicates whether the bounda was used). (2026-08-04, record)
- [x] `bounda_time_units` — time/length unit conversion in bounda_time. (2026-08-04)
- [x] `bounda_geometry_method` — node type (NODE/NODE_START_REFINED) for geometry. (2026-08-04)
- [x] `bounda_dof` — prescribes dofs (Dirichlet) by range or geometry. Alias of `bounda_unknown`. (2026-08-04)
- [x] `bounda_alternate` — skips a rotating bounda_dof between iterations. (2026-08-04)
- [x] `bounda_normal` — nodes slide in a plane (normal velocity cancelled by projection). (2026-08-04)
- [x] `bounda_water` — pore pressure from the water column (dens*g*Δz at the phreatic level). (2026-08-04)
- [x] `bounda_dof_radial` — prescribed radial velocity toward a point. (2026-08-04)
- [x] `bounda_dof_cylindrical` — prescribed cylindrical velocity around a line. (2026-08-04)
- [ ] `bounda_baseline_correction` (+`_parameters`, requires `bounda_time_smc` — niche SMC seismic signals).
- [x] `bounda_time_factor` — multiplier factor for bounda_time loads (Sprint 8, 2026-08-24; bt_factor: table 5.0 × 2.0 → sigyy 20 vs 10).
- [x] Complete `area_element_group_*` 13/13 — Sprint 8 (2026-08-24):
      `_element`/`_node`/`_method` (-any_but_not_all, integer N)/
      `_interface`/`_time` (re-evaluation per step) + sequence with the
      Professional `element_group` alias (copy BEFORE max_index),
      `_geometry_method`, `_interface`. FINDING: `_method` had been read
      in group.cc since 2014 but was NEVER registered.
      Tests aeg_node (sigyy -4/-2 A/B of the duplicated young) and aeg_seq
      (switch t=0.1: exact mixed -2.0 E1000/E2000).
      Inventory `bounda_time_o`/`smc_o` = OCR of `offset`; SMC (3)
      and until_data/value_minimum (2, require post_node_result)
      remain documented as pending. Test GOTCHA: `-ra a b` = RANGE.
- [x] `group_interface_*` COMPLETE 13/13 — Track A fully closed
      (Sprint 8, 2026-08-24): condif_conductivity (thermal mirror of
      groundflow_permeability), materi_expansion_normal (incremental
      eigenstrain on the normal force + mechanical strain_eff for
      gap/MC; pure history), tangential_reference_point 3D (t1
      perpendicular from the centroid, t2 = n x t1). Corrected checklist:
      group_interface_ground never existed; _materi_memory already existed
      (643865b); tangential_reference_point was missing.
      Tests iface_condif (T=2 only through the interface), iface_expansion
      (sigxx 2*kn*alfa*T vs 0), iface_tangref (f_t~0, f_t2=10.4).
      Suite 82/82.

**P3 COMPLETE for implementable items (2026-08-04)**: 14 features (constant, time_increment, time_offset, factor, factor_parabolic_x, found, time_units, geometry_method, dof, alternate, normal, water, dof_radial, dof_cylindrical). Only `bounda_baseline_correction` pending (niche, requires SMC).

#### P4 — Geotechnical materials (high effort)
- [x] `groundflow_pressure_factor` — multiplier of pore pressure when calculating total stress. (2026-08-04)
- [x] **Model families ALREADY IMPLEMENTED (verified and documented 2026-08-10, P4-A)**:
  - Hyperelastic: `group_materi_hyper_besseling`, `_blatz_ko`, `_mooney_rivlin`,
    `_neohookean`, `_reduced_polynomial`, `_volumetric_linear`, `_volumetric_murnaghan`,
    `_volumetric_ogden`, `_volumetric_polynomial`, `_volumetric_simotaylor`,
    `_hyper_stiffness` — hyperela.cc, all functional (tests blatz1, ho_mech1).
  - Viscoelastic: `group_materi_maxwell_chain` (viscoela.cc, test viscel1).
    `group_materi_maxwell_chain_nonlinear` REGISTERED but `visco_elastiticity_nonlinear()`
    (visconon.cc) is an empty STUB — not functional.
  - Viscosity: `group_materi_viscosity`, `_viscosity_heatgeneration`,
    `_viscosity_user` (viscosit.cc, test viscos1; `user_viscosity()` is a stub).
  - Damage: `group_materi_damage_mazars` + `materi_damage` (damage.cc, test damage1).
    **Bug FIXED (2026-08-10)**: accumulation of `epseq` in damage.cc:92 used
    `epseq += epseq + x` (duplicating) instead of `epseq += x`. Present in the original
    2014 GNU source. New test `damage2.dat` (non-equal biaxial) detects it
    (fixed dam=0.471973, buggy dam=0.789301).
  - Expansion: `group_materi_expansion_linear` (stress.cc:437) and
    `group_materi_expansion_volume` (materi.cc:166, density only) — tests expans1/2.
  - Viscoplastic: `group_materi_plasti_visco_exponential`, `_visco_power`,
    `_visco_always` (stress.cc:100-115,737-755). Missing
    `..._visco_exponential_limit` (hardcoded `EPS_VISCO=3`) and
    `_name`/`_values` variants.
- [ ] `group_materi_plasti_hypo_masin` (+ `_clay`, `_clay_advanced_parameters`,
      `_clay_ocr`, `_ocr`, `_structure`), `control_materi_plasti_hypo_masin_ocr_apply`.
      **P4-B1 PARTIAL (2026-08-10)**: `group_materi_plasti_hypo_masin` (basic law,
      5 params), `_structure`, `_ocr`, `control_*_ocr_apply` IMPLEMENTED via
      `masin.c` (C port of the authorized Fortran UMAT, validated to 5e-7) + dispatch
      in hypoplas.cc. End-to-end test hypomasin1.dat (sigxx -340.7 vs -334.8,
      e 0.6333 vs 0.6663). Pending P4-B2: anisotropic clay variant
      (alpha_G/alpha_E/alpha_nu/direction), Masin intergranular strain, visco,
      and the UMAT strength-reduction/visco variants (packages downloaded).
      **P4-B2 (2026-08-10)**: `group_materi_plasti_hypo_masin_clay` (anisotropic,
      5 params) + `_clay_advanced_parameters` (αG αf ay oc) +
      `_clay_avanced_direction` (diri) + `_clay_ocr` + `_clay_structure` +
      `control_*_clay_ocr_apply` + `group_materi_plasti_hypo_strain_intergranular_masin_clay`
      (R Ag ng mrat βr χ θ) IMPLEMENTED. Tests: hypomasin2.dat (αG=2: sigxx
      -429.6 vs -418.6 ref), hypomasin3.dat (intergranular: kernel OK, end-to-end
      with ~20% discrepancy due to equilibrium iterations — pending fix).
      **P4-B3 (2026-08-10)**: `group_materi_plasti_hypo_masin_clay_visco_jm`
      (ocparam beta_deg ksi gama_deg Dref) IMPLEMENTED via `masin_visco.c`
      (C port of umat_visco.f, Jerman-Masin 2020, validated: sig11 -82.5684
      identical to Fortran). Test hypomasin4.dat (sigxx -82.88 vs -82.57).
      **P4-B4 (2026-08-10)**: `group_materi_plasti_hypo_masin_clay_visco`
      (Dr Iv, Niemunis visco law from the manual) IMPLEMENTED from theory
      (without an authorized UMAT — soilmodels' "Niemunis" is HCA 2005, which is
      unrelated). masin_niemunis_visco_umat kernel with clay-derived defaults
      (lambda=λ*, ee0=e0, pe0=p0, betaR=1), creep clamp for
      stability. Test hypomasin5.dat (sigxx -104.1). Interface refactor:
      Dref moved to _clay_visco_jm to keep _clay_visco faithful to the manual.
- [x] `group_materi_plasti_tension_direct_normal` (+ `_automatic`) — **DONE 2026-08-17** (direct tension cut-off on a plane; `materi_direct_cutoff` in stress.cc; with `group_materi_plasti_tension_direct`)
- [x] `group_materi_plasti_mohr_coul_direct_normal` (+ `_automatic`) — **DONE 2026-08-17** (direct shear cut-off on a plane; `materi_direct_cutoff` in stress.cc; with `group_materi_plasti_mohr_coul_direct`)
- [x] `group_groundflow_permeability_vertical_stress` — kp = a/(sigv/sig0)^b
      with clamp [min,max], combined with group_groundflow_permeability.
      **IMPLEMENTED and VALIDATED (2026-08-11)**: groundda.cc groundflow_data.
      Key P4-E2b fix: nodal stress is read via db_dbl(NODE_DOF, inod,
      VERSION_NEW), not by manually indexing new_unknowns; the supplied h[] is
      a nodal-base indicator, not shape functions (average over nodes).
      VALIDATED: sigv=-100 -> kp=0.1; sigv=-200 -> kp=0.05 (the exact law).
      Test groundperm_vs.dat (middle-node pres 0.498756 vs 0.5, 0.25%).
- [x] `materi_plasti_hypo_*` variants of the hypoplastic kernel (lowangles, cohesion,
      intergranularstrain, pressuredependentvoidratio, wolfersdorff) — registered,
      verify logic and tests (P4-A1). **VERIFIED (2026-08-11, P4-A1)**: all 5
      variants work. Tests: hypo1 (wolfersdorff), hypo2/3/4
      (intergranularstrain), + 3 new: hypo_cohesion.dat (c=5, sigyy=-3945.4),
      hypo_lowangles.dat (rval=2, powxi=2, sigyy=-4263.7), hypo_pdvr.dat
      (-yes, sigyy=-943.0). Documented in
      manual-user/manual-developer/group_materi_plasti_hypo_wolfersdorff.md.

#### P4-E — Other soil models (SoilModels.com) — MASIN METHODOLOGY
Methodology established in P4-B1 (faithful port of the authorized Fortran UMAT → pure C
→ numerical validation to ~1e-6 against the original via a single-element driver →
integration with keywords/dispatch/tests → documentation). Reusable
infrastructure: `masin.c` as a kernel template, hypoplas.cc as the dispatch
pattern, validation drivers in validation-suite/reference-masin/.

The user downloads the UMAT from SoilModels on request (free login). Proposed
order by practical demand:
- [x] `SANISAND` (Dafalias & Manzari, non-cohesive sand, UMAT available) — P4-E1.
      **FUNCTIONAL PORT (2026-08-10)**: `sanisand.c` (~1600 lines of C) integrated into
      tochnog (keyword `group_materi_plasti_sanisand`, 19 params,
      `materi_history_variables 36`). End-to-end test hyposanisand1.dat passes.
      **LIMITATION**: validates to ~8% versus Fortran (not 1e-6 like Masin) because of the
      simplified adaptive elasto-plastic substepping. Constitutively
      correct (dense-sand hardening).
      **P4-E1b (2026-08-10)**: refined to ~3.5% (driver, step 20: C=-2873 vs
      F=-2777). Fix: tol_f=1e-6 (was 1e-3; the Fortran yield tolerance is
      independent of testing) + duplicate f_plas call removed.
      **P4-E1d (2026-08-10)**: intersect_DM fix — (1) the internal Newton
      loop accumulated xi prematurely (xip1 from fixed xi; Fortran uses
      xip1=xi+dxi); (2) bisection returned midpoint 0.5; Fortran
      uses xi from the Newton crossing (~0.018). Both bugs compensated:
      fixing only one worsened the global result. With both corrected: e matches
      to 0.007% and steps 1-11 to 0.1%; step 20 accumulates ~5.4% (fine plastic
      substepping).
      **P4-E1f (2026-08-10)**: DEFINITIVE intersect bug found — Fortran
      bisection NARROWS the interval (if fy05<0 -> y00=y05 else
      y11=y05); the port kept y00/y11 fixed (converged to 0.5). I ported the
      correct bisection: step 1 EXACT to Fortran (sig11=-189.9448,
      e=0.69833, a11=0.206539 — identical), e exact to 0.001% on every
      step, steps 1-8 to 0.12%. The identity of ALL physical
      functions was verified (no transcription errors). The residual
      divergence (step 20: a11 C=0.675 vs F=0.606) is ONLY the deviator.
      **P4-E1h (2026-08-10)**: diagnosed and closed as VALIDATED. De/Gt
      identical; the LDeR difference comes from the gradients (they depend on
      alpha). Decisive test: recompiling the SAME C with -O0 vs -O2 changes
      step-1 sig11 by 1.1e-3, ~20x MORE than the C-vs-Fortran difference
      (4.7e-5). UNDECIDABLE which is correct: the Fortran is another
      compilation with another operation order, not a truth. The late
      difference (6.3%) is the reproducibility limit between numerically
      equivalent implementations, amplified by (chaotic) adaptive substepping.
      e exact to 0.001% and steps 1-8 to 0.12% validate the physics. Bit-exact
      equality is not pursued (a mirage). Documented in both manuals.
- [ ] `PM4Sand` (Boulanger & Ziotopoulou, liquefiable sands) — P4-E2.
      **ONLY ARTICLES AVAILABLE (2026-08-10)**: the UMAT has NOT been downloaded
      (only the Boulanger & Ziotopoulou 2017 papers and related work). Implementing it
      with the Masin methodology requires the reference UMAT
      (SoilModels or UCD) for numerical validation. Without it, implementing from
      theory would be like the Dr/Iv visco (weak validation). Postpone until
      the UMAT is obtained. P4-E LESSON: implementing constitutive models
      proved challenging until CORRECT CALIBRATION was achieved
      (SANISAND required 6 debug iterations: intersect, bisection,
      tolerances); compiler operation order imposes a
      (non-bit-exact) reproducibility limit between equivalent implementations. For
      each new model: (1) obtain the authorized UMAT, (2) reference
      driver first, (3) validate against a published result or third
      implementation, not only against the UMAT.
- [ ] `Sand Hypoplasticity` (Gudehus/Bauer, wolfersdorff already covered in hypo.c —
      validation only) — P4-E3.
- [ ] `EMC` / others (ISA, barodesy, viscohypoplasticity) according to demand — P4-E4.
- [ ] Refactor `hypo.c` to idiomatic C (see P4-F) BEFORE porting more
      f2c kernels: each new model would be ported directly to clean C.

#### P4 pending items documented for the future (2026-08-11)
- **f2c signature of hypo_ (cosmetic)**: `hypo_` retains parameter
  declarations after the signature (1990s f2c style). It works and does not block;
  modernizing it (moving parameters into the signature) is risky without functional
  benefit. POSTPONED.
- **P4-C (blocked)**: `group_materi_plasti_tension_direct_normal` and
  `group_materi_plasti_mohr_coul_direct_normal` require
  `group_materi_plasti_tension_direct` and interface elements
  (`group_interface_*`) that do NOT exist in this base. It first requires evaluating
  whether interface elements are implementable. BLOCKED.
  **RESOLVED 2026-08-17**: interface elements (Track A) and the
  in-material `_direct` family (Track B) are implemented.
- **P4-E (new models)**: PM4Sand (no UMAT), Sand Hypoplasticity (only
  validate the already covered wolfersdorff), EMC/others (ISA, barodesy) according to demand.
  They require a reference UMAT or extensive calibration work. POSTPONED.

#### P4-F — Refactor of Fortran-adapted code (hypo.c) — idiomatic C
`hypo.c` is an f2c→pure-C port (wolfersdorff, 1380 lines, `static` locals,
f2c pointer notation, `f2c.h` with `integer`/`doublereal` types). Objectives:
- [x] Remove the `f2c.h` dependency (own `long int`/`double` types,
      `hypo_*` functions with explicit signatures). The binary no longer links libf2c
      (0 symbols); `f2c.h` only supplied typedefs. **DONE (2026-08-11)**: hypo.c
      converted to pure C (doublereal→double, integer/logical/ftnlen→long int,
      TRUE_/FALSE_/min/max/abs macros defined locally), `f2c.h` REMOVED
      (from hypo.c and from tochnog.h/tochnog-mod.h). Key bug: f2c.h `abs` was a
      macro that worked with double; without it, stdlib `abs(int)` truncated to
      int and broke hypo1-3. Validated: hypo1-4 + complete regression green.
- [x] Replace `static` locals and f2c-style pass-by-reference with per-integration-point
      state structs (reentrant, no global state).
      **DONE (2026-08-11, step 2)**: the 46 `static` locals in hypo.c
      converted to automatics (the 3 constants c__9/c_b45/c__81 remain
      read-only static const). The "may be uninitialized" warnings
      (tcohesion, c1, c2) are false positives: copy_/power_ are external
      functions that initialize them. Validated: hypo1-4 + complete regression
      (Masin, SANISAND, damage, groundflow) green. This makes hypo_ REENTRANT
      (enables future OpenMP). Note: regression confirms that no local
      variable depended on persistence between calls.
- [x] Remove f2c.h `min`/`max` macros that break standard C++
      (tochnog.h:45 already documents the workaround). **DONE (2026-08-11, step 3)**:
      no min/max macros in any .cc. math.cc (which defined its own max
      macro) uses ternaries; hypo.c uses ternaries (not scalar_dmax/dmin because
      hypo.c's C linkage cannot resolve math.cc's C++ mangling). The
      obsolete #undef min/max block in tochnog.h was removed in step 1.
- [ ] Expected speed benefit: low for wolfersdorff itself (the
      numerical code is the same); the gain is in readability, reentrancy and
      new kernels (masin.c is already clean C). Regression validation:
      hypo1-4 + hypomasin1.

#### P5 — Post-processing and output (medium)

#### P5-T — Tabular export + SQLite (programmatic post-processing) [PLAN APPROVED 2026-08-11]
Objective: SQLite store + optional CSV for post-processing with code (pandas,
statistical analysis, derived quantities, plots, stresses along lines).
OPTIONAL compile-time dependencies (SUPERLU/PETSC pattern: `tn_sqlite.h`
with `SQLITE_USE`; if compiled without support, requesting the feature
warns and continues with CSV). `libsqlite3-dev` is installed on this machine
(runtime already present).
- [x] **P5-T0**: conditional infrastructure — `tn_sqlite.h` (`SQLITE_USE`),
      makefile (`SQLITE_INCLUDE`/`SQLITE_LIB`), `sqlite.cc` (`SqliteDB`
      class with RAII, normalized schema). Install `libsqlite3-dev`. (commit 81d0d5d)
- [x] **P5-T1**: `control_print_tabular` — single-instant CSV (`-last`) +
      SQLite `primary` table writing. Reuses `db_dbl(NODE_DOF,
      VERSION_PRINT)` + `dof_scal_vec_mat` access (print_vt.cc pattern). (commit 1c677bb)
- [x] **P5-T2**: time series — multi-increment CSV with a `t` column +
      SQLite per step (print_history pattern). From the start. (commit 7904b4c)
- [x] **P5-T3**: C++ derived quantities (`template<int D> Tensor`, von Mises,
      Tresca, principal values with `matrix_jacobi`) → `derived` table. Integration
      with `print_vtk` (`POINT_DATA` without duplicating logic).
- [x] **P5-T4**: `tools/postprocess.py` (pandas+sqlite3): statistics, time
      plots, stresses along `geometry_line`, user variables → `user` table.

SQLite schema (normalized by tables, composite key `(node,t)`):
```
primary(node, t, ux.., sigxx.., exx..)     -- variables fijas
derived(node, t, vmises, tresca, sig1..3)  -- magnitudes C++
user(node, t, energia, ...)                -- variables Python
meta(key, value)                           -- malla, unidades, convencion
```
Adding quantities does NOT alter `primary` (separate tables by family; JOIN by
(node,t) in SQL/pandas).


- [x] `control_print_history_smooth` (8f8ad67, 2026-08-12),
      `control_print_vtk_dof` (b3e58a4, 2026-08-13).
- [ ] ~~`control_print_materi_stress_force`~~ — **DEPENDENT (2026-08-12)**.
      Requires `post_calcul_materi_stress_force` (stress integration
      over cuts), which does not exist in GNU. Non-trivial numerical
      post-processing, pending infrastructure.
- [ ] ~~`control_print_interface_stress*`~~ — **DEPENDENT (2026-08-12)**.
      Requires interface/contact elements (interface stresses), which
      GNU does not have (neither enums nor keywords). It implies rewriting part of the
      solver; outside the post-processing scope.
- [ ] ~~`control_print_gid_*` (several)~~ — **DISCARDED (2026-08-12)**.
      GiD is the only proprietary format considered; GNU's `print_gid_6` is
      old relative to recent changes, and GiD can import non-native
      formats (VTK, Gmsh, CSV). If a proprietary format must be coded,
      a standard format is preferable. Current standard coverage
      (VTK, GMSH, FRD, CSV/SQLite) is considered sufficient.
- [x] `control_print_gmsh` + `control_print_gmsh_dummy` +
      `control_print_gmsh_element_data` + `control_print_gmsh_node_method`
      (GMSH family, 2026-08-12).
- [x] `control_print_frd` + `control_print_frd_freecad` +
      `control_print_frd_prepomax` (FRD family, 2026-08-12).
- [ ] `print_group_data` (`strain_settlement_diagram*` DONE f6b8935
      2026-08-18; `post_point_move` DONE).
- [x] `condif_heat_edge_normal*` + `condif_heat_volume*`. **DONE 2026-08-24
      (Sprint 7)**: edge_normal (11 kw) shares machinery with
      groundflow_flux_edge in area.cc (MTYPES 7 + helpers
      flux_edge_companion); volume (9 kw) is a new block in condif.cc with an
      extended coord_ip signature + user stub. Tests condif_heat_edge
      (exact Fourier 2.0/1.0), condif_heat_vol (_element: analytic 0.25
      vs 0.5 for both) and condif_heat_vol2 (_factor x: analytic 0.5).
      Suite 73/73. Remaining in the condif block: `condif_convection_*` (7) and
      `condif_radiation_*` (7) — NOTE: the CONDIF_CONVECTION/
      CONDIF_RADIATION masters already exist in GNU with their _geometry (area.cc
      types 0/1): the restriction variants need to be registered.
- [x] `condif_convection_edge_normal*` + `condif_radiation_edge_normal*`.
      **DONE 2026-08-24 (Sprint 7) — COMPLETE CONDIF BLOCK (34/34)**:
      Professional names of the legacy condif_convection/radiation
      as area.cc types 7/8 masters (MTYPES 9, conv_rad_
      companion helper with 5 restriction variants; legacy intact).
      MAJOR GOTCHA: border_nodes_quad4 connects in the Z convention (1,2
      bottom / 3,4 top with the same x order), NOT ccw — an edge outside the
      table never fires silently; tests with area() must
      use Z. Tests condif_convec (analytic 0.5), condif_rad (T+T^4=1
      -> 0.7245 Newton 10 it) and condif_convec_el (_element without touching
      geometry -> exact T=0). Suite 76/76.
- [ ] `force_edge_projected*`, `force_volume*`, `force_gravity_geometry`.

#### P6 — Groundflow, contact, miscellaneous
- [x] `groundflow_total_pressure_limit`. **DONE 2026-08-24** (Professional
      manual 6.588 + dry/consolidation interaction 2.4.3: clamp of the
      solved pres after each solve on free nodes; with limit 0 and pres 0 the
      element is dry and skips the material-divergence term.
      Record-gated in GNU — Professional defaults to 0 without a record; here without
      a record there is no clamping, to avoid breaking models with legitimate positive pres;
      difference documented. Tests `groundflow_total_pressure_limit/_dry`,
      suite 59/59). (`groundflow_seepage_*`, `groundflow_phreatic_*` and
      `groundflow_flux_edge_normal*` DONE 2026-08-20, see entries below).
- [x] `groundflow_pressure_atmospheric`. **DONE 2026-08-24** (documentation +
      verification; the code is inherited from GNU sfnet 2014 — clamp in
      `groundflow_phreatic_coord()`, groundfl.cc — and the keyword does NOT exist in
      Professional 2024. Default 0 cancels SUCTION above the phreatic level;
      the sign described in manual-developer/bounda_water.md was inverted
      and was corrected. Tests `groundflow_pressure_atm`/`_def`, suite 57/57).
- [x] Groundflow consolidation switches: `groundflow_consolidation_apply`,
      `control_groundflow_consolidation_apply`,
      `group_groundflow_consolidation_apply`.
      **DONE 2026-08-20** (groundfl.cc: `materidivergence` term gated by
      global/timestep/group; database.cc fix — `CONTROL_OPTIONS_SKIP_GROUNDFLOW_MATERIDIVERGENCE`
      was duplicated as NONLINEAR and was not parsed). Test `groundflow_consolidate_off`.
- [x] Unsaturated van Genuchten model: `group_groundflow_nonsaturated_vangenuchten`,
      `group_groundflow_nonsaturated_eps_permeability`,
      `groundflow_nonsaturated_apply`, `control_groundflow_nonsaturated_apply`.
      **DONE 2026-08-20** (groundda.cc: S(phi_p) law, unsaturated capacity
      c = csat + n*dS/dphi_p, permeability ki = krel(S)*ksat,i with Mualem;
      `groundflow_saturation` dof stores S per node). Tests
      `groundflow_vangenuchten` and `groundflow_nonsaturated_off`.
- [x] Crack pressure + groundflow interface: `group_groundflow_total_pressure_tension`,
      `group_interface_groundflow_capacity`, `group_interface_groundflow_permeability`,
      `group_interface_groundflow_total_pressure_tension`.
      **DONE 2026-08-20** (materi.cc: static pressure from water_height if the
      largest epp eigenvalue exceeds plastic_tension_minimum; interface.cc:
      lumped capacity, flow through q=pe*(pres1-pres2), static pressure if
      strain_normal > strain_normal_minimum). Tests `groundflow_total_pressure_tension`
      and `groundflow_interface`.
- [x] `groundflow_flux_edge_normal*` family (11 keywords): prescribed water
      flux normal to the edge → nodal flux in the pres dof (area.cc).
      **DONE 2026-08-20** (principal + _geometry + _time/_sine/_factor +
      _element/_element_group/_element_node/_element_node_factor/
      _element_side/_node restrictions). Test `groundflow_flux_edge`.
- [x] `groundflow_phreatic_level_multiple*` family (7 keywords): several indexed
      phreatic levels, each owning part of the domain
      (_element/_element_group/_element_geometry/_node) and `_static` for
      static pressure. **DONE 2026-08-20** (groundfl.cc: _find + integration
      into _coord and _apply). Test `groundflow_phreatic_multiple`.
- [x] `groundflow_seepage_*` family (eps, geometry, node): boundary with outflow
      only, automatic exit point. **DONE 2026-08-20** (bounda.cc:
      if Darcy flux projected onto the outward normal is incoming, the
      boundary is closed; if it exits, pressure is imposed). Test `groundflow_seepage`.
- [x] Contact: `contact_apply`, `contact_plasti_friction`,
      `contact_target_element_group`, `contact_target_geometry`/`_switch`.
      **DONE 2026-08-19** (contact.cc: apply gate, Mohr-Coulomb friction,
      target filter by group, geometry alias).
- [x] `contact_heat_generation` + `control_contact_apply`.
      **DONE 2026-08-24** (contact_heat_generation = Professional name
      for legacy contact_heatgeneration: new keyword + dual reading at the
      point of consumption, Q=η·Ff·vf physics inherited from GNU; WITHOUT a PUT alias —
      it aborts in the parallel loop. control_contact_apply: gate per timestep
      indexed by ICONTROL, any -no wins. Tests contact_block
      (penalty stops the block: disy≈-0.003), contact_ctrl_apply (-no:
      exact free fall -0.055) and contact_heatgen (thermal, new name);
      flowing value: friction_energy scales exactly with the factor. Suite 62/62).
- [x] `control_distribute*`. **DONE 2026-08-24 — P6 CLOSED**:
      Professional layout (4 slots, -normal/-lognormal) in distri.cc alongside
      the GNU legacy (triplets, ho_othr4 intact). _parameters mean/std of the
      value (lognormal via mu_ln/sigma_ln), reproducible _seed (negative ran1 idum),
      _correlation_length per direction (>1e12 constant field,
      exponential kernel normalized to variance 1, _correlation_distance
      default 4L), _minimum_maximum clamp. group_* -> per-element delta in
      ELEMENT_DISTRIBUTE_VALUES (+= from get_group_data gives the exact draw);
      node-like -> replace. Tests cdist_normal/corr/clamp with exact calibrated
      targets. Suite 70/70. Complete P6 block: groundflow,
      contact, change, control_data, control_distribute.
      (`control_data_*` DONE 2026-08-24: activate (destructive deletion of
      records), arithmetic+double (-plus/-minus/-multiply/-divide, -ra, -all),
      copy+factor and copy_index+factor (data_copy_apply helper; d'alembert
      node_inertia->node_force -1 covered). control_data_save DISCARDED
      (only consumer: print_gid_save_difference, GiD family discarded;
      SQLite/CSV equivalent). Tests cda_arith/copy/activate with exact generic
      targets + physical relaxation. Suite 67/67.
      GOTCHA: control_timestep's 2nd number = block DURATION, not final
      time — a control_data_* record fires once PER STEP.
      `control_reset_dof*` + `control_reset_value_*` DONE b6eaee4 2026-08-13
      and spatial variants 3024d24 2026-08-18; `control_change_dataitem_apply`
      DONE bdcdeaf 2026-08-13.)
      **NOTE 2026-08-12**: `control_data_put` and `control_distribute` are in
      database.cc (verify status).
- [x] `control_mesh_generate_interface_geometry` (generate_interface family,
      2026-08-17), `slide_axisymmetric` (3024d24, 2026-08-18),
      `materi_displacement_relative` (96eabda, 2026-08-17),
      `group_interface_materi_plasti_tension_direct` (Track A Phase 3,
      9c2f4c8, 2026-08-14).

### Control file
- Complete inventory: `ProjectDocs/inventario-features-faltantes-2024.txt` (718 lines).
- **Exhaustive tracking**: `ProjectDocs/SEGUIMIENTO-CONVERGENCIA.md` — list of ALL
  Professional vs GNU features with status, date/commit for each implemented
  feature, discarded features with reasons, and verification record.
- Mark each feature with `[x]` when implementing it and verify its test.
- At the end of each session: save progress to memory (Engram) with the updated plan.

---

## 6c. Convergence gap with Tochnog Professional — limiting-factor study (2026-08-12)

### Global metric

Comparing the keywords documented in the Professional manual
(`UserManual-professional.txt`, `N.M keyword` sections) against those
registered in GNU `database.cc`:

- **856** keywords in Professional
- **252** present in GNU (**29 %**)
- **604** missing

The gap is not uniform: there are infrastructure clusters that block
entire families, and purely additive clusters (new keywords over
existing infrastructure).

### Execution metric (the one that matters for convergence)

- **197 GNU 2014 tests** (`external-downloads/sfnet/extracted/test`,
  `test-2014.zip`) run today with **100 % keyword coverage**: the
  364 keywords used by those tests are all recognized by GNU
  (the 4 apparently "faltantes" — `echo`, `derivatives`,
  `end_initia`, `number_of_space_dimensions` — are sections of the
  `initia` block that the parser handles separately, not `database.cc` keywords).
- GNU is therefore **backward-compatible with its own suite** (2014).
- **The convergence gap with Professional is the inputs that we
  cannot run**: the 604 keywords without infrastructure or with
  partial infrastructure. The operational metric is "what percentage of a
  Professional input starts and gives physically correct results",
  not the keyword count.
- **Source of truth for prioritization**: the Professional changelog
  (`external-downloads/professional/changes-site-archive.txt`). The
  recent/active features are those a Professional 2024 user
  would expect.

### Infrastructure limiting factors (block entire families)

1. **Interface elements (`interface`)** — **ABSENT in GNU**.
   Professional has an entire family (automatic bar2/bar3/
   tria3/tria6 → quad4/quad6/prism6/prism12 conversion with `control_mesh_convert`, and
   ~15 `group_interface_*` keywords: kn/kt stiffness, direct Mohr-Coulomb,
   tension_direct, gap, memory, conductivity, groundflow). GNU does not
   have any INTERFACE enum. **Blocks**: `control_print_interface_stress*`,
   `control_reset_interface*`, `interface_gap_apply`, the entire
   `group_interface_*` family, and the interface elements themselves.
   → Requires: new element type + interface stiffness assembly
   (high effort, touches the solver core).
   **Current-status evidence**: the Professional changelog confirms that
   the interface family is active and recent (2022: "Re-introduced
   `group_interface_materi_plasti_tension_direct`", "Changed
   `group_interface_gap`"), not legacy — see Track A.

2. **Plastic contact** — partial in GNU. `contactspring` and
   `control_mesh_generate_contactspring*` exist (element generation), as do the
   `GROUP_CONTACTSPRING_*` enums, but **without registered keywords** for
   contact plasticity (cohesion, friction, automatic direction,
   memory). **Blocks**: `group_contact_spring_plasti_*`,
   `contact_plasti_friction`, `contact_apply`. → Requires: constitutive
   contact law on contactsprings (medium-high).

3. **Limited `post_calcul`** — GNU has generic `post_calcul`
   (operations on dofs), but **not** `post_calcul_materi_stress_force`
   (stress integration over cuts → forces/moments). **Blocks**:
   `control_print_materi_stress_force`. → Requires: stress-integration
   routine over sections (medium).

4. **Beams with plasticity** — `group_beam_*` is missing
   (direction_z, shear, force_moment_plasti), as is `control_print_beam*`.
   GNU has beam elements but the plastic-property family and
   its post-processing are absent. → Medium.

### Purely additive clusters (no new infrastructure)

- **`control_mesh_*`** (~50 missing): truss/beam generation, extrude,
  delete, remove, convert, merge. GNU already has the
  `control_mesh_*` core; most are additive variants.
- **`force_edge_*`** (~44 missing): multilinear load factors,
  projected loads, etc. They are variants of the existing `force_edge`.
- **`control_print_*`** (~60 missing after discarding gid): dof, node,
  vtk_*, history_smooth — mostly post-processing over
  existing infrastructure (print_tabular/gmsh/frd pattern).
- **`group_materi_*`** — new material models (some already done:
  masin, sanisand, wolfersdorff; P4-E models missing).

### Conclusion

- Total convergence is **much greater than 604 keywords**: the real gap
  is measured in infrastructure, not keywords.
- The **most structural limiting factor is the interface family** (elements +
  plasticity + post-processing), which is completely absent.
- The next limiting factors by impact order: plastic contact,
  force post_calcul, plastic beams.
- The rest (mesh, edge forces, post-processing) is additive and
  incremental with the pattern we have already mastered.

### Convergence strategy — tracks C → B → A (2026-08-12)

Agreed priority: **Track C (additive, immediate value) → Track B
(recent Professional features) → Track A (interface
infrastructure, project with its own specification)**.

#### Track C — Additive clusters (immediate value, established pattern)

New keywords over existing infrastructure; each with a suite
test. Closure criterion: keyword implemented + documented
(manual-user/developer) + test green.

- [x] `control_mesh_generate_truss`, `control_mesh_generate_beam` and variants
  (`trussbeam`, `_loose`, `_macro`; the `control_mesh_*` core already exists).
  **VERIFIED 2026-08-13** — already implemented in generate.cc
  (`generate_beam_truss`); gen1 (truss) and genbeam1 (beam) tests added
  to the harness. Docs created.
- [x] `control_print_dof` (nodal post-processing; dofs + coordinates in
  plain ASCII). **DONE 2026-08-12** (`_id`/`_smooth_*`/`_line`
  variants pending).
- [x] `control_print_history_smooth` (history smoothing; feasible, no
  new dependencies — the only one of the original 3 in the P5 block that does not
  require infrastructure). **DONE 2026-08-12**.
- [x] `force_element_edge_multi_linear_factor_x` (multilinear edge
  load over the existing `force_edge`). **DONE 2026-08-13**
  (multilinear multiplier in x over force_element_edge).
- [x] `control_print_vtk_dof` (print_vtk variant: filter the written
  fields). **DONE 2026-08-13** (`_coord`/`_empty`/`_node_method`/
  `_other` pending).
- **Track C COMPLETE (2026-08-13)**. Next: Track B (recent
  features from the Professional changelog).

#### Track B — Recent Professional features (from the changelog)

**STATUS 2026-08-13**: 2 features completed (`control_reset_dof`,
`control_change_dataitem_apply`); `bounda_time_until_force` already existed;
the remaining 4 are **PENDING UNTIL LATER** (user decision
2026-08-13 — moving on to Track A):

From the changelog (`changes-site-archive.txt`), a Professional
2024 user would expect these. **Pending**:

- `materi_displacement_relative` (i.c.w. `materi_velocity_integrated`) —
  **DONE 2026-08-17**: relative `disr*` dof with the reference re-synchronized
  on a timestep change (`control_timestep`) and displacement reset
  (`control_reset_dof`); integration in `dof.cc`; validated with `mat_rel`
  and `mat_rel_reset`.
- `strain_settlement_diagram*` (stress-dependent settlements) —
  **DONE 2026-08-18**: complete family implemented
  (`mesh_activate_gravity_time*` gradual activation + `strain_settlement_parameters`
  creep with saturation + `strain_settlement_diagram*` parameter dependence
  on dofs); validated with `mesh_act_grav`, `strain_settle`, `strain_settle_diag`.
  `_method`/`_stiffness_factor` (method 2) implemented.
- [x] `control_reset_value_dof` (and `control_reset_dof`, `_value_constant`,
  `_value_dof_diagram`, `_value_method`). **DONE 2026-08-13** (verified:
  hisv0 reset to 0.55; sigyy→hisv0 diagram; -use/-add/-multiply methods).
- [x] Other `_value_*` distributions (exponent/linear/log/power/sqrt/
  multi_linear). **DONE 2026-08-18** (spatial distributions in x/y/z in
  `data.cc`; `_linear` validated with `reset_value_linear`).
- `group_materi_plasti_mohr_coul_direct_normal` and
  `group_materi_plasti_tension_direct_normal` (+ `_automatic`) —
  **DONE 2026-08-17**: the in-material `mohr_coul_direct`/`tension_direct`
  family implemented as a direct stress cut-off on a plane
  (`materi_direct_cutoff` in stress.cc); validated with materi_direct,
  materi_direct_mc and materi_direct_auto.
- `bounda_time_until_*` (already implemented: bounda_time_until_force)
- [x] `control_change_dataitem_apply`. **DONE 2026-08-13** (with -no it ignores
  change_dataitem: hypo1 targets are met; without apply the geometry
  changes and the targets fail).
- `slide_axisymmetric` — **DONE 2026-08-18** (2πr scaling of friction;
  the `slide_axi` test validates the axisymmetric model with normal force and
  active friction; the exact dynamic discriminator remains documented as a
  validation limitation).
- `control_mesh_generate_interface_geometry` — **DONE 2026-08-17**
  (`control_mesh_generate_interface` + `_geometry` + `_method`; generates
  interfaces between groups with a shared face; quadratic faces
  subdivided into linear interfaces)

#### Track A — Interface infrastructure (IN PROGRESS 2026-08-13)

Technical design phase completed. See `ProjectDocs/DESIGN-INTERFACES.md`
for the physical model, code-base analysis (how it fits into elem.cc
using the spring.cc pattern), the 4 phases and the proposed validation
test.

Phase status:
- Phase 1 (elastic kn/kt element + `group_interface`): **IMPLEMENTED AND
  VALIDATED (2026-08-13)** — interface_element() in interface.cc; the assembly
  sign was corrected (`-sign*stress*dir`); physical limits
  correct (kn→∞ welded, kn→0 free; see DESIGN-INTERFACES.md).
- Non-interpenetration strategy decided: **implicit penalty +
  control_timestep_iterations** (without line-search/arc-length); stiffness
  updated per iteration in Phase 3 (contactspring pattern).
- Phase 2 (automatic `control_mesh_convert` conversion): **IMPLEMENTED
  (2026-08-14, 3D 2026-08-16)** — bar2→quad4: creates 2 duplicate nodes
  displaced along the normal, rewrites the element, reconnects neighbors on the
  other side with `control_mesh_convert_element_group`. Validated (test
  iface_conv: nodes 7,8 created at x=0.99, blocks reconnected). 3D:
  tria3→prism6 and quad4→hex8 (test iface_conv3d). The call was moved to
  `step_start` to convert before the first `element_loop`.
- Phase 3 (constitutive law): **IMPLEMENTED (2026-08-13, +memory 2026-08-16)** —
  `group_interface_gap` (validated: with a gap the interface opens and the block
  separates at velix=29.5; without a gap it resists at velix=-3.24),
  `group_interface_materi_residual_stiffness`,
  `group_interface_materi_plasti_tension_direct`,
  `group_interface_materi_plasti_mohr_coul_direct` (MC/tension in
  smoke validation), `group_interface_materi_memory`
  (`-updated_linear`/`-total_linear`, commit `643865b`).
- Phase 4 (post-processing): **IMPLEMENTED (2026-08-16)** —
  `control_print_interface_stress` 2D (normal sign from accumulated strain,
  line cut; sigt read from the `element_interface_force_tang` history)
  and 3D (centroid + sign + sigt1 +
  sigt2, `_3d_geometry` filter, `_3d_order -x/-y/-z` order).
  3D interface (prism6/hex8, 2 tangents, `force_tang2` history) and
  3D conversion (tria3→prism6, quad4→hex8) implemented (`d57faf4`).

The `group_interface_*` family (11 keywords) is documented in the
tracking document. No reference tests in sfnet — validation with a dedicated
two-block test.

**Already present in GNU** (mark `[x]`): `control_mesh_switch`,
`groundflow_pressure_factor`, `group_groundflow_permeability_vertical_stress`,
`control_print_history_factor`, `control_print_data_versus_data_factor`,
`bounda_time_on_off`, `force_point`, `check_used`,
`bounda_factor_parabolic_x`, `group_materi_plasti_maximum_iterations`
(the changelog lists it as `materi_plasti_maximum_iterations*`).

#### Track A — Interface infrastructure (independent project)

Interface elements are **active and recent** Professional
features (2022 changelog: "Re-introduced
`group_interface_materi_plasti_tension_direct`", "Changed
`group_interface_gap`"), not legacy — the family is a real convergence
gap. It is the most structural limiting factor and touches the solver core,
so it deserves its own specification and design.

Proposed phases:

1. Interface element type + stiffness assembly (kn/kt).
2. `control_mesh_convert` (bar2/bar3/tria3/tria6 → quad4/quad6/prism6/
   prism12) and `control_mesh_generate_interface_geometry`.
3. `group_interface_*` family (~15 keywords: stiffness, direct Mohr-Coulomb,
   tension_direct, gap, memory, conductivity, groundflow).
4. Post-processing: `control_print_interface_stress*`,
   `control_reset_interface*`, `interface_gap_apply`.

---

## 6b. Architecture decision: C vs C++ (2026-08-11)

### Context (evidence)

- The project is compiled as C++ (`.cc` with g++), but the actual C++ used is only
  `ofstream`/`cout` (21 output files). Zero `std::vector`, `std::map`,
  RAII or templates in the process code.
- The constitutive kernels (`hypo.c`, `masin.c`, `masin_visco.c`, `sanisand.c`)
  are pure C after P4-F (reentrancy, stable ABI, Fortran port).
- The calculation core uses flat arrays with manual indexing
  (`element_matrix[indx*nnol*npuknwn+indx]`) and `get_new_dbl/get_new_int`
  (= `malloc` without RAII).
- `MDIM` is a compile-time constant (`#define MDIM 3`), which enables
  fixed-dimension templates.

### Decision

**C++ is used where it provides real value; there is no global "C++ evolution" and
not everything is moved to pure C.** The criterion is by layer, according to cost/benefit:

| Layer | Language | Reason |
|------|----------|-------|
| Constitutive kernels | **Pure C** | Reentrancy, stable ABI, Fortran port (P4-F). Decision closed. |
| Calculation core (assembl/solve/element/db) | Plain C (untouchable) | Stable for 40 years, uses LAPACK/BLAS; templates would only add marginal clarity at the cost of regression risk. It is NOT rewritten. |
| **New layer** (post-processing, SQLite, derived quantities) | **Modern C++** | Here C++ provides: RAII for `SqliteDB`, `std::vector`/`std::map` for buffers and series, `template<int D> Tensor` for fixed-dimension quantities (2D/3D). This is not ostream for ostream's sake — it is resource management and type safety. |

### Reasons for the decision

1. **Pure C loses nothing today**: the real bottleneck is
   assembly/solve with LAPACK — a `std::vector` does not accelerate that, and
   a C++ rewrite of the core is an enormous risk without a measured benefit.
2. **C++ helps where resource and type management matters**: RAII prevents
   `sqlite3*`/buffer leaks (the 40-year-old `get_new_dbl`+manual `free` pattern);
   fixed-dimension templates (`Tensor<D>`) eliminate manual indexing
   and bounds checks in new code.
3. **C++ refactor of assembly ONLY if profiling justifies it**: if
   a bottleneck in element loops is ever measured, `Tensor<MDIM>` templates
   can accelerate them — but incrementally by module,
   never as a global rewrite.
4. **Closed decisions remain**: P4-F (pure-C kernels) is not reversed.

### Practical consequence

- New kernels remain in pure C.
- The P5 layer (SQLite, tabular, derivatives) is implemented in modern C++
  (RAII + containers + `Tensor<D>`).
- The core is not touched except for a critical bug.

---

## 7. Ideas to explore (future projects, not planned)

### 7.1 Export to Paraview
- Via `control_print_vtk_*` (Professional manual P5 features).
- High post-processing value: result visualization in Paraview.

### 7.2 pytochnog library (Python wrapper)
Objectives:
- **Preprocessing**: generate meshes and `.dat` files from Python.
- **Launch calculations**: execute tochnog from Python, including in loops
  (parameterization) or in parallel (multiple simultaneous calculations).
- **Result analysis**: read result databases
  (tn.dvd, tn.log, .his) for plots, extrema, load combinations,
  etc.
- Suggested architecture: subprocess to launch tochnog + parsing of
  output files (or C++ bindings if library integration is chosen).
- Related: the `include` feature (already implemented) enables input
  parameterization from Python by generating included files.

### 7.3 Unblocking blocked P2 features
- `control_mesh_rotate`: UNBLOCKED (2026-08-04). 3D elements
  implemented: HEX8 (via the general tensorial formula in polynom.cc, `npol=2`) and PRISM6
  (explicit triangular-prism shape functions in polynom.cc). `mesh_rotate_3d`
  in mesh.cc converts quad4→hex8 and tria3→prism6 (rotates around the y axis).
  Requires `number_of_integration_points` (≥8 for hex8, ≥6 for prism6) in
  initialization. Pending: n>1 rotational segments (multi-layer).
- `control_mesh_keep_node`: UNBLOCKED (2026-08-04) using `delete_node()` +
  `db_delete_index()`, which already existed in delete.cc.

---

## 8. Tochnog Professional elements (inventory and status)

### 8.1 Current status (2026-08-04)

| Element | Status | Notes |
|---|---|---|
| `-bar2/3/4` | ✓ | Truss/bars |
| `-tria3/6` | ✓ | 2D |
| `-quad4/9/16` | ✓ | 2D |
| `-tet4/10` | ✓ | 3D (explicit shape functions) |
| `-prism6` | ✓ | 3D (new, 2026-08-04) |
| `-hex8` | ✓ | 3D (general tensorial formula) |
| `-hex27`, `-hex64` | enum+name | Referenced by the general formula (npol=3/4) but not verified |
| `-quad6/8` | **MISSING** | 2D quadratic/transition |
| `-prism12/15/18` | **MISSING** | 3D higher-order prisms |
| `-hex18/20` | **MISSING** | 3D higher-order hexahedra |

### 8.2 Missing higher-order elements

- **`-quad6`** (6 nodes: quad with 2 sides of 3 nodes, for
  tria6/quad9 transitions) — transition shape functions.
- **`-quad8`** (8 nodes, serendipity) — mixed tensorial formula.
- **`-prism12/15/18`** — prisms with quadratic sides (PRISM6 extension).
- **`-hex18/20`** — serendipity/transition hexahedra (HEX8 extension).

Implementation: add shape functions + integration points in `polynom.cc`
(same pattern as PRISM6/the general formula). The infrastructure (enum,
database.cc, generic elem.cc) is already in place.

### 8.3 Membrane and plate (future project — noted)

- **`membrane`**: 2D elements WITHOUT bending stiffness (in-plane tension only).
  Feasible: based on existing QUAD4/TRIA3. Requires a membrane formulation
  (plane-stress state, no rotational dofs).
- **`plate`**: 2D elements WITH bending stiffness (transverse displacements
  + rotations). MORE COMPLEX: adds rotational degrees of freedom (Reissner-
  Mindlin or Kirchhoff), which affects assembly and the solver.
- Recommendation: membrane first (based on plane elements), plate afterward.
- The user is NOT considering shell for now (definition and coupling complexity).

### 8.4 Beam

- **`-beam`**: exists in the enum (`BEAM`) and `beam.cc` exists (2D beam with 3
  dofs/node: NDOF=3, NNOL=2, NDIM=2, plus `beam_3d`). BUT it is not registered
  as a mesh element in database.cc with data_length. The 2024 manual lists
  only `-bar2/3/4` in 1D — beam is a feature of the original GNU version.
  Verify how it is activated (whether through another mechanism) before deciding.

### 8.5 Post-convergence: BEAM3D and PLATE (SCHEDULED 2026-08-27)

Features BEYOND Professional convergence (not in the manual or
inventory). Prospective analysis with code evidence (elem.cc:493-533:
`BEAM → beam_3d()`, `TRUSS → truss()`, `TRUSSBEAM → both`; NO
plate/shell branch — the `shell` name in database.cc:5967 is dead code).

- **REAL `beam_3d` (spatial beam, 6 dofs/node)** — the current `beam_3d()` is a
  PLANAR beam projected onto a plane (2 forces + 1 moment per node, via
  `group_beam_plane`). A true 3D beam requires: a 12×12 matrix (axial +
  torsion + 2 bending planes), a local 3D frame (orientation by reference
  point or 3rd node — to be designed, risk of degenerate cases), torsion
  (J, G), results with 12 components in local axes, consistent mass.
  Nonlinear with large rotations (corotational) = another level.
  **Estimate: 3-5 batches (~2-4 sessions).** Beam infrastructure already
  exists (beam_3d, ELEMENT_BEAM_MOMENT, control_print_beam_force_moment).

- **`plate` / flat plate** — in-plane behavior (membrane, plane
  stress) and out-of-plane behavior (bending, Mindlin-Reissner) DECOUPLED: in a linear
  flat plate the stiffness is block diagonal → they are built separately and
  superposed. 5 dofs/node (disx disy w rotx roty) or bending only (3 dofs:
  w rotx roty). No drilling dof (rotz is NOT needed in a flat plate). Main
  numerical risk: **shear locking** → selective reduced integration.
  Storage of moments/shears per integration point + post-processing.
  **Mandatory validation: patch test + Timoshenko solution** (there is no
  manual example — the project verification rule does not apply).
  **Estimate: 2-4 batches (~1 week)** — simpler than it appears because of
  the in-plane/out-of-plane decoupling (confirmed 2026-08-27).

- **NOT scheduled: pure shell (general curved shell)** — the difficult one: curvature
  couples membrane-bending and the **drilling dof (rotz)** appears, which is poorly defined in
  plate theory (zero stiffness in the continuum) → requires stabilization
  (Allman / Hughes-Brezzi / MITC) + anti-locking interpolations. That is indeed a
  large project in itself.
