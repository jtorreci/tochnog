# User manual in LaTeX with tcolorbox annotations (+ class B triage)

Objective: a typeset user manual of Tochnog GNU built from `ProjectDocs/manual-user`, with boxes for the new
commands, the divergences with the Professional and their criteria, and the Professional-suspect behaviour.
Branch `dev/user-manual`. Delivery: ask-on-risk, work-unit commits. Runner: `latexmk -lualatex` for the manual,
`scripts/build_safe.sh` for any code change of the class B triage.

## Specs

- S1 (L1) "quiero que trabajemos en el manual de usuario y de desarrollador. Tenemos tanto el manual de GNU como
  el de professional. Me gustaría adoptar una plantilla más elegante". Elegant LaTeX template.
- S2 (L1) "empleando tcolorboxes podemos introducir los comandos nuevos, las divergencias con Professional y con
  qué criterios las hemos resuelto y dónde hemos pensado o encontrado que Professional podía tener fallos y cómo
  los hemos abordado". Box kinds: new in GNU; divergence and its criterion (class A); Professional-suspect and
  what the GNU does (class D). Fed from `ProjectDocs/DIVERGENCES-PROFESSIONAL.md`.
- S3 (L3, L4) Base: our `ProjectDocs/manual-user` pages ("quizá nuestro manual actual (498 páginas) es más
  completo que el GNU y nos cueste menos meter ahí los tcolorboxes"); the structure and general chapters of the
  GNU manual 3.0 (2014). Every keyword of the Professional manual (1147, `pro-keywords-2026-11-24.txt`) gets an
  entry: 420 have a page, 203 more are described in the GNU 3.0 text (GPL), the other 524 need new text.
  Assumption: the Professional manual is used to understand a record, its text is not copied (proprietary).
- S4 (L3) "mientras se redacta el manual, vamos actualizando las divergencias de tipo B": triage the 62 class B
  rows; each decision is the owner's, one question at a time; rows move class or close with tests.
- S5 (L1) Milestones only, no work now: "un manual de desarrollador más comprensible que el que hay ahora y un
  manual de ejemplos".

## Tasks

| ID | S# | route | status | commit |
|---|---|---|---|---|
| T1 | S1, S2 | inline | done (L5): KOMA scrbook, Libertinus/Inter/Source Code Pro, 4 box kinds | 3bca16a |
| T2 | S2, S3 | inline | first version done (L5); polishing open: formulas, 24 rows without page, 489 overfull | 3bca16a |
| T3 | S3 | inline | pending: general chapters from GNU 3.0 | - |
| T4 | S3 | tbd (batches) | pending: entries for the 727 keywords without a page | - |
| T5 | S4 | explorer + inline | round 2 done (L28): K09, PPD, C26/C90, C27, K12, F3-ULDISP, DOF-ELEMENT-DOF-SET (part), DOF-LIMIT-PRESCRIBED, MESH-MAP-HEX20; feature-end verifier pending | this commit |
| T7 | S4 | inline | C26/C90 print files = Professional (L12-L13) | this commit |
| T8 | S4 | inline (Pro measurement: 1 explorer) | done (L15): C27 FRD layout = Professional except class D C27-FRD | this commit |
| T9 | S4 | delegated writer (worktree; parallel with T8, disjoint print_gm.cc) | done (L16): C27 gmsh layout = Professional except class D C27-GMSH | dfb23eb + this commit |
| T10 | S4 | inline | done (L19-L20): K12 post_calcul -prival order, privec pairing, item names = Professional | this commit |
| T11 | S4 | inline | done (L21-L22): F3-ULDISP class A with a warning | this commit |
| T12 | S4 | inline (mapping: 1 explorer) | done (L23-L26): DOF-ELEMENT-DOF-SET partly, f and work = Professional | this commit |
| T13 | S4 | inline (docs) | in progress: class B triage round 3 (L30-): C72, SPH-TRUNC, C29 -> D; C50 = Pro; C46d = Pro; C38 = Pro + D; C39-DEATH = Pro; C40 = Pro + D; SINE0 = Pro; RELAX = Pro; C142 -> D; LINCALC = Pro + C; C94 = Pro; LAST-STEP-STRETCH = Pro; C93 = Pro + B C144; NODE-NO-STIFFNESS-VELOCITY = Pro; ELEMENT-INTPNT-DOF-TEMPERATURE + ELEMENT-DOF-DISPLACEMENT = Pro; BEAM-AXIAL-FREE = Pro (stale); BEAM-UPDATED-LINEAR = Pro; C116 = Pro (Rankine tension) + D + C option TENSION-NORM; C124 = Pro + B C145/C146; C127 = Pro + B C147; C128 = Pro; C129 = Pro (+ include continuation fix); INVESTIGATE: C68b -> D (name/sign = Pro); C68c = Pro (+ B C151, C MC-HS-KAPPA-FALLBACK); C61 -> D (Pro slow convergence); C89 -> D (gap without the dilatant opening = analytic; + B C152); C2 = Pro (no difference); F3-CONDIF = Pro (+ D DERIV-MESH-LAG, C DERIV-ALL-DOFS, CONDIF-DATA-DEFAULT); C41 = Pro (default iterations 3 with mpc, lower corner; + B C153); C39-UPD2 = Pro (edge spatial factors at the reference coordinates; + D WATER-EDGE-REFERENCE, B C154, F3-INSTEP evidence); K15 = Pro (nodal kap absolute recovery; mohrcou2 input default); K18 closed (disk1, force6 = Pro; validation_11 = PPD; interface_patch = C61); K19 = Pro (stale audit values); DMG-UPD = Pro (stale); C117 small steps = Pro (viscoplastic return fix), large-step residual B; C135/C154 = Pro for force_edge (consistent quadratic sides), force_edge_normal exact vector load (+ D C135-EDGE-NORMAL), C154 residual = A FOLLOW-MATERIAL-ITERATION; C136 = A C136-GEDA-NO-NODAL (-no projection drifts in both; -yes exact, also with control_mesh_map); C144 merged into it; C14 = D C14-CURVED-NORMAL + node_normal printed; C22 = D C22-HYPO12-DT (Pro not dt-converged); C140 = Pro (opening tolerance 1e-12, L87); C153 = Pro (prescribed slave makes the tie inert, L88); C146 = Pro + C PRINT-DATABASE-YES (L89); C156 = Pro (step counters, L90); VG-SUCTION-DOF = Pro for the saturation + B VG-KREL + C VG-POST-CALCUL (L91-L92); C152 = Pro (accumulated strain records) + C INTERFACE-STRAIN-INCREMENT + B RESET-INTERFACE-TIMING (L93-L94); C141 = Pro (prism6 interface first tangent c0-c2; normal stress = A C75, L95-L96); C145 = Pro (stiffless dof diagonal dt + Pro iteration rules, released load at the old state, default 3 iterations with deletion, L97-L99); C147 -> D (tria6 master tie, quadratic patch test, L100); C148 = Pro for tensor masters (window eps x shortest node spacing, closest point; + B C148-TRIA3-WINDOW, L101); C148-TRIA3-WINDOW = Pro, C149 -> tria3 rule + D C149-TET4-UNSIGNED-VOLUME (L102); VG-KREL -> D (Pro exp(-c ga phi) against the manual Mualem) + default krel floor 1e-4 = Pro (L103); + B VG-GSAT-MIXED-GROUPS (L104) -> D (Pro smooths the nodal saturation iterations + 1 times per step, L105); VG-SUCTION-DOF vertical stress = Pro (point materi stress, L106), interface crack term -> D VG-SUCTION-DOF-CRACK (Pro inert, GNU implements the manual crack pressure, L107-L109); + B GF-PORE-PRESSURE-GROUPS (L110) = Pro (L111) + C GF-GROUP-NO-DATA; RESET-INTERFACE-TIMING = Pro (both resets once, before the first step of the index, L112); STRESS-RECOVERY-BIRTH = Pro (born element enters the incremental recovery whole, L113) + B STRESS-RECOVERY-INCREMENTAL; deaths = Pro (surviving elements absolute at the shared node, L114), row stays open; METHOD1-VELI-ACTIVATION = Pro (strict start time, L115) + B METHOD1-MACRO-ROUNDING, STRAIN-RECOVERY-BIRTH; STRAIN-RECOVERY-BIRTH = Pro (strains absolute at birth/death, L116) + B EMPTY-NODE-VELI = Pro (dormant node keeps veli, L117); METHOD1-MACRO-ROUNDING = Pro (macro coords corner + i x spacing, L118); C50-MULTIGROUP-SIDE1 = Pro (first-position rule, L119); ELEMENT-INTPNT-DOF-ZERO-RECORD = Pro (L120); K14 = Pro (Wolffersdorff hyhis slots, L121); C84-REFUSE = Pro (contact springs / interfaces in post_element_force, L122); C117 -> D (bracketed visco rate solve, L123); C151 = Pro (previous-iteration kappa / kapsh in the return, new B C157, L124); STRESS-RECOVERY-INCREMENTAL = Pro (absolute recovery with materi_strain_total, L125); CONTACT-TARGET-REQUIRED -> C (GNU extension, L126); PROC-MAX skipped (F6 dependency); DOF-ELEMENT-DOF-SET closed, VOID-START-LOST -> D (L127); C157 left open (L128); PRISM12-INTERFACE implemented = Pro at the points, nodal element_dof -> D (L129) | - |
| T6 | S4 | explorer + inline (docs: 1 delegated writer, parallel with test fixes) | done (L10): K09, `pres` dof in the Professional convention | this commit |
| M2 | S5 | milestone | developer manual, more comprehensible | - |
| M3 | S5 | milestone | examples manual | - |

## Log

- L1 (2026-11-25) Owner: "ahora, quiero que trabajemos en el manual de usuario y de desarrollador. Tenemos tanto
  el manual de GNU como el de professional. Me gustaría adoptar una plantilla más elegante y partir del manual
  GNU. empleando tcolorboxes podemos introducir los comandos nuevos, las divergencias con Professional y con qué
  criterios las hemos resuelto y dónde hemos pensado o encontrado que Professional podía tener fallos y cómo los
  hemos abordado. Después, pero esto para anotarlo en milestones, hay que trabajar en un manual de desarrollador
  más comprensible que el que hay ahora y un manual de ejemplos. Todo esto si ya estamos en un estado de
  convergencia estable con Professional que nos permita empezar a pensar en la distribución"
- L2 (2026-11-25) Evidence: no LaTeX source of the GNU manual exists (3.0 2014 PDF, 163 pages; 2011 docx);
  pandoc not installed; lualatex, latexmk, tcolorbox installed. Convergence: 1145/1147 keywords, suite 1426 OK,
  229 divergences of which 62 class B (about 38 "open"/"not decided"): stable enough to write the manual, the B
  rows to be triaged before a release.
- L3 (2026-11-25) Owner: "me parece bien. Si te parece, mientras se redacta el manual, vamos actualizando las
  divergencias de tipo B"
- L4 (2026-11-25) Owner: "quizá nuestro manual actual (498 páginas) es más completo que el GNU y nos cueste menos
  meter ahí los tcolorboxes". Measured: 498 md files, about 163k words; 420 of 1147 keywords have their own page,
  1006 are mentioned; of the 727 without a page, the GNU 3.0 text describes 203.
- L5 (2026-11-25) T1/T2: `ProjectDocs/user-manual/` (`tochnog-manual.sty`, `tochnog-user-manual.tex`,
  `scripts/manual_gen.py`, stdlib only, no pandoc). lualatex build 692 pages, no missing glyphs. Generator report:
  1149 entries (Pro list), 421 with text, 728 pending, 848 "new in GNU 2026" (name absent from database.cc at
  a2407e0), 78 topic pages in an appendix, 229 divergence rows -> boxes, 24 rows without a page (to place),
  104 pages in Spanish flagged "translation pending". Design: badge for new records instead of a box (848 boxes
  would be noise); a page's "Differences" section is replaced by the typed boxes when DIVERGENCES rows map to it.
- L6 (2026-11-25) T5 class B triage map (read-only explorer, 62 rows). FIX: C26 C29 C50 C46d C38 C39-DEATH C40
  K09 SINE0 RELAX LINCALC C94 C93 NODE-NO-STIFFNESS-VELOCITY ELEMENT-INTPNT-DOF-TEMPERATURE BEAM-AXIAL-FREE C90
  C116 C124 C127 C128 C129. INVESTIGATE: C68b C68c C61 C89 C2 F3-CONDIF C41 C39-UPD2 K15 K18 K19 DMG-UPD C117
  C135-MAP1-RING C136-GEDA-NO-HEX27. TO-A: F3-ULDISP SOLVER-DEFAULT PPD K12 PROC-MAX DOF-ELEMENT-DOF-SET
  DOF-LIMIT-PRESCRIBED MESH-MAP-MID-NODES MESH-MAP-HEX20 REMOVE-INACTIVE-RECORDS. LIMITATION: C14 C22 C46c C58 K14
  INTPNT-H-LENGTH ELEMENT-DOF-DISPLACEMENT C84-REFUSE C120 PRISM12-INTERFACE. CLOSE-STALE: C39-TRUSS13 K21.
  TO-D: C72 SPH-TRUNC. TO-C: C27. Round 1 (bookkeeping, recorded owner decisions, verified): SOLVER-DEFAULT,
  MESH-MAP-MID-NODES, REMOVE-INACTIVE-RECORDS -> class A with SEGUIMIENTO discard rows; C39-TRUSS13 (663cbcb,
  td_check truss13; rest is C128) and K21 (rest is C72) removed, recorded in SEGUIMIENTO. PROC-MAX stays B
  (scheduled for F6). Counts A 58, B 57, C 46, D 66, total 227.
- L7 (2026-11-25) K09 owner: "Prefiero opción 2, pero me pregunto ¿sería muy complicado añadir un DOF
  hydraulic-head de modo que tengamos tanto la respuesta GNU (que creo que es la físicamente correcta) como la que
  da manual y professsional (que nos sirve para ahorrarnos cálculos en postproceso)?" then "agrégalo. Probablemente
  la diferencia de signo sea la diferencia entre medir la traza de la matriz de tensiones entre el número de
  dimensiones o medir la presión hidrostática (que es la opuesta)".
- L8 (2026-11-25) Pro measurement (column of 3 quad4, probes p1-p5): Pro `pres` = p_total + rho*g_y*y = -gamma_w*H
  (H the hydraulic head; the sign is the compression-negative convention, as the owner said). GNU `pres` = p_total -
  rho*g_y*(z_L - y), the excess over the level hydrostatic: pres_Pro = pres_GNU + rho*g_y*z_L; identical without a
  level. With a level, a prescribed `bounda_dof -pres` means different things: bottom -4 gives total -4 in the Pro,
  -54 in the GNU. The GNU quantity stays available as `post_calcul -groundflow_pressure -dynamic_pressure`.
- L9 (2026-11-25) Owner: "si, perfecto" to moving `pres` to the Professional convention (instead of a `head`
  operator). Task T6.
- L10 (2026-11-25) T6 done. Explorer map (14 code sites, 14 tests); the Darcy flux has no gravity term, so the dof is
  the potential. Code: `groundflow_phreatic_coord` total = pres - rho*g*z always (level and static-height give the
  static only), dry nodes bounded to rho*g*z_L, `_static` nodes static + rho*g*z, `-topres` (level: pres = load,
  measured; else load + rho*g*z), `bounda_water`, skeleton always gets the total (multiple levels included),
  `-dynamic_pressure` without a level = total, `groundflow_addtopressure` added once (was twice); helper
  `groundflow_phreatic_level_reference` removed. Pro equality: probes p1-p5, q1-q4, h1/h2, dp3 and 8 corpus inputs in
  `pres` and total pressure (remaining diffs pre-existing: nodal gvelx under an inclined level, piping round-off).
  Tests groundflow_pres_head1..7 (RED observed for 1-4; head6 old -90 measured; head5/7 old behaviour from the code);
  9 old-convention tests converted. Suite 1433 OK / 0 FALLO, 226/226. New rows VG-SUCTION-DOF (B, pre-existing raw
  dof in van Genuchten / vertical-stress permeability / interface crack) and PRES-DYNAMIC-NO-LEVEL (C). Counts A 58,
  B 57, C 47, D 66, total 228.
- L11 (2026-11-25) Owner: "clase A con el criterio GNU" for PPD (`post_point_dof` of recovered fields). Row moved
  to class A, SEGUIMIENTO Descarte row, manual pages updated. Counts A 59, B 56, C 47, D 66, total 228. Next: C90/C26.
- L12 (2026-11-25) Owner: "seguimos al Professional en las dos" (C90 and C26). Task T7.
- L13 (2026-11-25) T7: Professional probes c90c26 p1-p6 (scratch): dof files `<dof>.<suffix>` + `coord_<idim>.<suffix>`,
  %.12e, rewritten per print, `-yes` rejected by the Professional (kept as GNU extension = -separate_index); history
  `<record>[_<index>][_<item>].his`, index omitted for no-index records, number omitted for length-1 records, `smooth_`
  prefix, integer records not smoothed. RED md5 on 2ce5879, GREEN byte-equal. Found DOF-ID-DEFAULT (Pro: no node
  column without the record; manual/GNU -yes) -> class D row, test pins the record. Counts A 59, B 54, C 47, D 67,
  total 227.
- L14 (2026-11-25) Owner: "sigamos al Pro salvo en derivatives y documentemos esa pequeña divergencia" (C27). Tasks
  T8 (FRD) and T9 (gmsh), inline and sequential (one build tree; no parallel-writer reason). Route: measure the
  Professional, byte-compare where possible.
- L15 (2026-11-25) T8: Pro FRD measured by an explorer (41 probes, scratch c27/frd/SPEC.md). print_fr.cc rewritten:
  Pro header, Tochnog numbers, linear corner elements, 1PSTEP/100CL per block, scalar/vector/matrix order, post_calcul,
  BOUNDA_X/Y/Z, BOUNDA_D, BOUNDARY (mesh_boundary_nodes, extracted from mesh_boundary_set), FORCE_GR, REACTION, 9999
  at the end of the run (print_frd_end), _%03ld/_%04ld files. Not copied (class D C27-FRD): derivative blocks, matrix
  columns xz/yz swapped, 3C count without quad9/prism18, tria6 with 4 nodes, negative zero. Probes byte-equal to the
  Pro except those, roundoff and known solution differences; residual: BOUNDARY of tet10/prism18 (element_normal_sides).
  Tests control_print_frd_layout1-7 (md5 = Pro, date lines out) + control_print_frd_matrix1. Suite 1443 OK / 0 FALLO.
- L16 (2026-11-25) T9: writer in worktree dev/c27-gmsh (3d58afa), cherry-picked as dfb23eb: print_gm.cc in the Pro layout,
  record element_flux_temperature (elem.cc), tests control_print_gmsh_layout1/2, _files1, _derivatives1 (pro_msh_check).
  Merge: both units had extracted a boundary helper; kept the gmsh signature mesh_boundary_nodes(on_boundary, element_on)
  and adapted print_fr.cc. Merged suite 1447 OK / 0 FALLO, 226/226. DIVERGENCES: C27 out of B, class D rows C27-FRD and
  C27-GMSH; counts A 59, B 53, C 47, D 69, total 228. Residuals in BACKLOG C27 (boundary of tet10/prism/bar3 meshes,
  gmsh node_bounda_force, 2D beam rotation).
- L17 (2026-11-25) Independent verifier (feature end, Risk item 3): 3 blockers + 1 docs blocker, fixed in one correction
  batch: FRD heap overflow on a single hex27 (mesh_boundary_nodes buffer sized with db_highest_index), gmsh missing
  node_force_gravity (print_force_gravity_nodal shared with the FRD FORCE_GR), gmsh post_calcul operator named
  "total" instead of "total_pressure" and -privec as 9 scalars instead of 3 vector blocks, docs claiming -yes_sequential
  accepted. Recheck limited to those: all fixed; regression tests control_print_frd_hex27_1,
  control_print_gmsh_records1 (block names = Pro), control_print_gmsh_privec1. Advisory (pre-existing): GNU post_calcul
  names have no underscore (ve0xsig vs Pro ve0x_sig, calcul.cc). Suite 1450 OK / 0 FALLO, 226/226.
- L18 (2026-11-25) Owner: "sigamos a Pro" (K12: -prival order/sign and post_calcul result names with underscore). Task T10.
- L19 (2026-11-25) Owner, on the names (they reverse the class A C109 decision of 2026-11-04): "cuestiones de nombre,
  salvo que nos fuercen a un cambio grande, que lo comentamos, seguimos a Pro". Standing rule for naming questions.
- L20 (2026-11-25) T10: Pro probes k12 (scratch): -prival ascending (-20 5 10), -privec same order; labels
  <operator>_<unknown> (abs_temp, a_sig, n_sig, p_sig, va0_ept, ve0x_sig, s_sig, sd_ept); Pro rejects -mises/-phimob and
  aborts on -absol of stress/velocity (GNU-only, unchanged). Found a GNU defect: matrix_jacobi eigenvectors are columns,
  sort() moved rows, so off-axis vectors got another value; fixed in calculate_operat (failure.cc uses the same sort,
  not touched: advisory). Shear probe = Pro incl. signs. post_calcul_modify1/2 targets now = Pro; checks renamed
  (a_dis.44, a_vel.82, a_ept); new test post_calcul_prival1. Rows K12 and POST-CALCUL-LABEL-NAMES closed; counts A 58,
  B 52, C 47, D 69, total 226. Suite 1452 OK / 0 FALLO. Independent verifier deferred to the end of the triage round.
- L21 (2026-11-25) Owner on F3-ULDISP: "Vale, me parece bien, pero como lo hacemos ahora realmente no está mal, ¿no? es
  que no sé si dejar nuestro comportamiento y sacar una advertencia ... o dar el error y activar check_error -no";
  after the evidence (GNU with/without displacement identical, Pro rejects): "sí, advertencia y clase A". Task T11.
- L22 (2026-11-25) T11: check_updated_linear_displacement() (check.cc, called once from input.cc) warns when an
  explicit -updated_linear group meets materi_displacement. Test materi_updated_linear_displacement1 (targets + one
  warning). Row F3-ULDISP moved B -> A; counts A 59, B 51, C 47, D 69, total 226.
- L23 (2026-11-25) Owner on DOF-ELEMENT-DOF-SET: "sí, mídelo primero". Probe des w1 (3 quad4 cantilever): f and work
  differ from the Pro at the integration points themselves, stresses equal; Pro f = law value, work = Δσ:Δε.
- L24 (2026-11-25) Owner: "sí, investiga f y work primero". Explorer: materi.cc never writes f/work into the
  integration point; the slots hold the node values of the previous iteration interpolated back (stored only because
  the 9-slot epp window of elem.cc overruns), nodes = lumped projection; formulas correct.
- L25 (2026-11-25) Owner: "si, me parece muy lógico. Adelante".
- L26 (2026-11-25) T12: f/work written in the integration point, explicit in the elem.cc restore/store lists, recovered
  with strain_recovery_weight (materi.cc + general.cc denominator), dof_element_dof -yes. Probes w1-w3: ip, node and
  record values = Pro (w2 with yielding). void not changed (GNU evolves it at the nodes). Test materi_work_f_intpnt1.
  Suite 1454 OK / 0 FALLO before adding the test.
- L27 (2026-11-25) Owner on DOF-LIMIT-PRESCRIBED: "si, a mi también me parece más correcto lo que hace GNU. Si el dof
  prescrito está fuera de límites, archivar ese valor no es físico". Row moved B -> A (docs only); counts A 60, B 50,
  C 47, D 69, total 226.
- L28 (2026-11-25) Owner on MESH-MAP-HEX20: "vale. Realmente ahora no se pierde mucho al llevar a hex27. Lo dejamos como
  A y documentamos como limitación que resolveremos cuando se implemente hex20". Row moved B -> A (docs only); counts A 61,
  B 49, C 47, D 69, total 226. Class B triage round 2 closed; next: independent verifier over 967a0c5..this commit.
- L29 (2026-11-25) Independent verifier over a4ddf4c..0a99919: K12, F3-ULDISP, f/work pass (failure.cc not affected),
  suite 1455 OK. Blocker: nonlocal-f models change stresses (examp19 sigxx 0.112096 -> 0.115507). Owner: "opción 1,
  acepta el cambio y documéntalo". Test materi_plasti_f_nonlocal_recovery1, docs; advisories filed as C137 (sort of equal
  eigenvalues), C138 (MCALCUL 20), C139 (post_calcul names not accepted as input). Verifier worktree removed.
- L30 (2026-11-25) Owner: "tercera ronda" (class B triage round 3, 49 rows). Explorer map first, then one question
  per row as in rounds 1-2.
- L31 (2026-11-25) Round 3 order from the L6 map (PROC-MAX skipped, scheduled F6): TO-D rows first. C72 owner: "clase D"
  (Pro-side residuals Stokes gap and cd_method rotation). Counts A 61, B 48, C 47, D 70, total 226.
- L32 (2026-11-25) SPH-TRUNC owner: "clase D" (Pro applies the history factor on a truncated last step starting on the
  first-loading curve, -3.2; GNU keeps the analytic -2.8). Counts A 61, B 47, C 47, D 71, total 226.
- L33 (2026-11-26) C29 owner: "sí, mídelo primero y sigamos a Pro". Measured: the Professional parses 1..ndim conductivity
  values but uses only the first one. Owner: "seguimmos el manual y documentamos bien que no seguimos a Pro porque no hace
  algo correcto y que aunque lo que adoptamos no es perfecto, permite avanzar hacia la anisotropía real". Implemented
  diagonal conductivity (RED: "I do not know : 0.1"; GREEN: tests condif_conductivity_anisotropic1/2). Counts A 61, B 46,
  C 47, D 72, total 226.
- L34 (2026-11-26) C50 owner: "si" (align the interface node order with the Professional), then "si, investiga el origen
  de las diferencias y la profundidad de los cambios a realizar para dar resultados alineados, o para falsar los
  resultados de Pro" and "si, verifica y documenta". 14 Professional probes could not falsify it (stress -1.833333 in
  every case). Fixed in interface_convert(): listed groups receive the duplicates (both/neither side = Professional
  error), 2D -quad4 no longer reconverted on later steps (hex8 with zero stress), no slot swap; side 1 = listed side or
  lowest-numbered neighbour. RED 7/7, GREEN 7/7, 14/14 probes = Professional. Row removed from class B (closed by
  following the Professional): A 61, B 45, C 47, D 72, total 225. Risk item 3 -> independent verifier at round end.
- L35 (2026-11-26) C50 independent verifier: no blockers, claims 1-7 PASS (49 inputs vs baseline and Professional; 31
  invariant inputs byte-identical). Advisories filed: C50-MULTIGROUP-SIDE1 (several listed groups: Professional side-1
  half order depends on the list, rule not identified; same results), C140 (2D pure shear: GNU interface shear 0,
  Professional -0.506; pre-existing, parent spot check reproduced), C141 (prism6 interface normal stress -1.0055 vs
  -1.1788; pre-existing). Counts A 61, B 48, C 47, D 72, total 228. Suite 1465 OK / 0 FALLO.
- L36 (2026-11-26) C46d owner: "sigamos con C46d", then "si, intenta resolver lo de que se ignora -method1". Measured:
  the partly-activated-element residual was already gone (column = Professional to 3e-12); -method1 was ignored (results
  = -method2). Implemented: -method1 element out of the calculation before its start time (elem skip + dormant nodes,
  1e-10 start tolerance). RED: test failed (nodes above the front moving); GREEN; Professional passes the same test.
  Residuals class B: METHOD1-VELI-ACTIVATION (one extra veliy increment at activation in the Professional, rule not
  identified), STRESS-RECOVERY-BIRTH (incremental nodal stress with materi_strain_total, pre-existing, also group_time).
  Counts A 61, B 49, C 47, D 72, total 229.
- L37 (2026-11-26) C38 owner: "vamos a por C38". 26 Professional probes: freeze -yes at index i acts after i (k u frozen
  at the end of i for the following indices, recaptured by a later -yes, index 0 captures before the first step); -no is
  ignored by the Professional. Owner: "me parece bien. Registra la pequeña divergencia que mantenemos y documéntala"
  (follow the Professional, -no releases at the end of its index: class D SUPPORT-FREEZE-NO). RED 5/5 (parse-only),
  GREEN 5/5; 23/26 probes = Professional to 9 digits, 3 = the -no release. Counts A 61, B 48, C 47, D 73, total 229.
- L38 (2026-11-26) C39-DEATH owner: "sigamos con C39-DEATH". Probes: free dead-group nodes already = Professional with
  the default global_node_dof_empty -yes (the row predated it); with -no the Professional still applies bounda_dof to
  the nodes of inactive elements (death, birth, -method1), the GNU did not. Fixed in bounda_node_dormant(). RED 3/3,
  GREEN 3/3, 14 probes = Professional. Row removed from class B: A 61, B 47, C 47, D 73, total 228.
- L39 (2026-11-26) C40 owner: "adelante". Probes: the Professional stops ("a target element has all nodes on the
  boundary of the mesh") only when a contacter is inside such a target element; hex8 targets never detected by the GNU
  (side test vs ndim, non-cyclic face lists, swapped quad weights, 3-value weight buffer). Fixed in contact.cc /
  project.cc: hex8 top/bottom/y faces = Professional to 1e-7; Professional x faces give no contact -> class D
  HEX8-TARGET-X-FACE. New class B CONTACT-TARGET-REQUIRED (Professional stops without a target record; 2014 inputs rely
  on it). 4 tests. Counts: A 61, B 47, C 47, D 74, total 229.
- L40 (2026-11-26) SINE0 owner: "adelante. Para apuntar para el futuro: quiero que estudies
  https://altelmer.github.io/ElmerStudio/index.html ¿es factible plantear algo similar para tochnog o incluso meterlo
  como plugin de elmerstudio?" (ElmerStudio study recorded for later, not started). Probes: frequency 0 = constant
  amplitude in bounda_sine and the edge *_sine loads, 0 in force_volume_sine / condif_heat_volume_sine (Professional).
  math.cc sine_term(); 6 tests; 15 probes = Professional. New BACKLOG C142 (groundflow edge flux pressure x10).
  Row removed from class B: A 61, B 46, C 47, D 74, total 228.
- L41 (2026-11-26) RELAX + C142 owner: "adelante con RELAX. Investiga C142". RELAX: Professional results identical
  with and without control_bounda_relax (E 2: relaxed force = bounda_time value, not the reaction); only the
  index check vs control_timestep differs -> input.cc. 3 tests. C142: the Professional scales
  groundflow_flux_edge_normal by the last dtime (its nodal bounda_force -pres does not) -> class D
  GROUNDFLOW-FLUX-EDGE-DTIME, test groundflow_flux_edge_normal_dtime1. Counts: A 61, B 45, C 47, D 75, total 228.
- L42 (2026-11-26) LINCALC owner: "adelante. En paralelo, puedes ir mirando el tema Elmerstudio??" ElmerStudio study
  by a background agent (Engram "ElmerStudio feasibility study for Tochnog"). LINCALC: plasti_apply / control_plasti_apply
  / linear_calculation_apply gate truss, interface MC, beam hinge, contact spring plasticity, not group_spring_plasti
  (Professional); group_truss_plasti <compression> <tension>, one value = class C TRUSS-PLASTI-ONE-VALUE. 9 tests.
  New BACKLOG C143. Counts: A 61, B 44, C 48, D 75, total 228.
- L43 (2026-11-26) C94 owner: "adelante con C94. Por el esfuerzo, creo que es más factible heredar de ElmerStudio (o de
  otro, hay que buscar) las partes interesantes y desarrollar un frontend propio. Hablaremos de esto" (front-end:
  recorded in Engram, to discuss). C94: Professional law x(1+(wished-n)/8), at the maximum keep + /4 not below the
  minimal time step + no history line, minimal-time-step stop / -no clamp, 1 <= min < wished < max; top.cc. 4 tests.
  New class B LAST-STEP-STRETCH (owner decision pending). Counts: A 61, B 44, C 48, D 75, total 228.
- L44 (2026-11-26) LAST-STEP-STRETCH owner: "alinéalo con el Pro y revisa los targets". Professional: last step stretched
  only below 1 % of a step (24 probes). top.cc 0.5 -> 0.01. Suite: only freq_timeint (2014) counts changed (11 steps,
  = Professional on a Professional-dialect copy); checks updated. Tests control_timestep_last_step1/2; new user page
  control_timestep.md. Counts: A 61, B 43, C 48, D 75, total 227.
- L45 (2026-11-27) C93 owner: "si, alinéalo con Pro". Professional: post_element_force with
  global_element_dof_apply -no = -yes (quad4/tria3/hex8 bending, bar2, control_post1); the nodal fallback was
  measured and rejected. GNU: -no integration-point stress store (polynom.cc, elem.cc, materi.cc) read by
  pef_intpnt_dof() (calcul_force.cc). New class B C144-GEDA-NO-PLASTIC (plastic -no nodal state). Tests
  post_element_force_element_dof_no1..4. Counts: A 61, B 43, C 48, D 75, total 227.
- L46 (2026-11-27) NODE-NO-STIFFNESS-VELOCITY owner: "vamos con ello". Professional (nnsv p1-p3, p8, p9): with
  global_node_dof_empty -no a node only connected to empty / not alive elements gets velocity 0 and no displacement
  increment per component without bounda_dof; other dofs kept. bounda.cc node_dof_empty_apply(). Tests
  global_node_dof_empty2 (corrected), global_node_dof_empty_no_velocity1/2. Counts: A 61, B 42, C 48, D 75, total 226.
- L47 (2026-11-27) ELEMENT-INTPNT-DOF-TEMPERATURE owner: "venga". Professional (eidt t1-t5): element_intpnt_dof = interpolated
  principal dofs (vel, temp, pres), displacement 0, point states. GNU cause: -1 index of unused strain blocks made the elem.cc
  copy lists take slots 0..7. Fix: >=0 guards (write + restore), principal dofs written. Also closes the displacement of
  ELEMENT-DOF-DISPLACEMENT (LIMITATION list); residual class B ELEMENT-INTPNT-DOF-ZERO-RECORD. 7 expected lines corrected
  (displacement slots only). Tests element_intpnt_dof_temperature1/2, element_intpnt_dof_pressure1. Counts: A 61, B 41, C 48,
  D 75, total 225.
- L48 (2026-11-27) BEAM-AXIAL-FREE owner: "dale". Professional (baf): free axial dof solves, stays 0. GNU with the -total_linear
  default (F5 T2 V4d) already = Pro with Bi-CG, SuperLU, pardiso: stale, no code change (an empty-row exclusion in so.cc was
  tried and reverted: -updated rows are held by the chord rotation after iteration 1). New class B BEAM-UPDATED-LINEAR: Pro
  accepts -updated with materi_velocity_integrated and is linear; GNU co-rotational gives singular / arbitrary axial velocity.
  Tests beam_axial_free1..3. Counts: A 61, B 41, C 48, D 75, total 225.
- L49 (2026-11-27) BEAM-UPDATED-LINEAR owner: "mejor como Pro, si no da divergencias o cosas sin sentido". Correction of L48:
  the Professional -updated beam is not linear; one step looked linear because it uses the step-start geometry. Probes bul
  (10 steps): Pro axes and length from the geometry at the start of each step; -updated_linear = linear. GNU beam_local() now
  the same (all 3D probes = Pro); 2D beam_2d unchanged (Pro 2D singular). The free axial dof with -updated drifts in both
  versions (Pro velx 1.5009 = GNU). group_beam_memory_updated1 0.2399880 -> 0.24. Tests group_beam_memory_updated_steps1/2,
  group_beam_memory_updated_linear1. Counts: A 61, B 40, C 48, D 75, total 224.
- L50 (2026-11-27) C116. Owner: "si. En principio GNU parecía combinar bien superficies de fluencia. Estudia si es
  diferencia de criterio y no error". Measured: the rate-independent combination agrees with the Pro (one positive
  principal stress, 1e-5); the difference is the tension surface (GNU norm of the positive principal stresses, Pro
  Rankine). Owner: "esto es muy geotécnico. El modelo de Rankine es aceptado en suelos, pero por ejemplo en compresión
  hidrostática anticipa la plastificación en multicompresión frente a los datos empíricos. Me parece bien seguir al Pro,
  pero deberíamos documentar bien el criterio, porque por ejemplo en un VonMises+Daño la combinación GNU me puede
  parecer más correcta". Done: plasti.cc f = largest principal - sig_t; 15 probes = Pro; tests
  group_materi_plasti_tension_rankine1/2, group_materi_plasti_tension_vonmises1; user page group_materi_plasti_tension
  (criterion, former GNU criterion, multi-surface rule). Viscous multi-surface: Pro ignores the tension surface (elastic
  with f_t 2), GNU uses the most violated surface -> class D C116-VISCO-MULTI-SURFACE. Counts A 61, B 39, C 48, D 76,
  total 224. Risk: item 3 (every input with group_materi_plasti_tension and more than one positive principal stress).
- L51 (2026-11-27) C116 option. Owner: "creo que es mejor tener un flag para activar el criterio anterior y documentar
  el posible uso diferencial (suelos-materiales plásticos o metálicos)". Done: GNU-only INTEGER record
  group_materi_plasti_tension_norm (requires group_materi_plasti_tension), -yes = former norm criterion. Differential:
  pre-C116 binary vs new binary with -yes, node_dof/element_dof identical on 19 suite inputs (18 with a .dbs). Pro stops
  with "I do not know : group_materi_plasti_tension_norm". Tests group_materi_plasti_tension_norm1/2; user page
  sections "Norm criterion" and "Which criterion to use"; DIVERGENCES class C TENSION-NORM (C 49, total 225). The former
  doc value sigyy -0.413 was wrong for the plane-strain bar (measured -0.0909), corrected.
- L52 (2026-11-27) C124. Owner: "sigue, sigue". Done: element_delete_factor and element_rhside_delete external
  (database.cc). Pro probes (delete_geometry_direct2): factor per step 0.7/0.6/0.5/0.4 = Pro; with gravity
  element_rhside_delete = Pro (max 5.0, diff 0). Factor alone breaks the .dbs as input (Program error ...
  element_rhside_delete), both together run. Suite check after delete_geometry_direct2. New class B: C145 (gravity,
  node 7 vely -8.8e9 vs Pro -740, pre-existing), C146 (control_print_database -separate_* write tn.tmp).
  Counts A 61 / B 40 / C 49 / D 76 = 226.
- L53 (2026-11-27) C127. Owner: "si, seguimos. Me está gustando que en esta revisión de divergencias nos están
  apareciendo cuestiones nuevas no detectadas que están suponiendo un improvement real del programa, incluso sobre el
  Pro ¿no te parece?". Done: mpc_inside_weights (mpc.cc) = clamped location of an accepted node (Pro: quad4 clamped
  iso, tria3 zero negative barycentric + renormalize); mpc_iso_invert split from mpc_weights_polish also finds the
  corner nodes point_el missed. 11 Pro probes equal except the acceptance at 1.2e-3 (MPC-ELEMENT-GROUP-EPS-ISO).
  Differential vs HEAD on 40 mpc inputs: only eps_iso1 (intended) and a wall-clock time_calculation. Tests
  mpc_element_group_eps_iso1 (records), _eps_iso3, _eps_iso4; suite 1551 OK / 0 FALLO. New class B C147 (tria6 master:
  Pro linear corner interpolation, GNU quadratic). Counts A 61 / B 40 / C 49 / D 76 = 226.
- L54 (2026-11-27) C128. Owner: "adelante". Done: mpc_node_apply (mpc.cc) eliminates a tie inside the solve when its
  slave is free and at least one master is free (before: all masters free). Every truss13 tie has a bounded master, so
  all were value-constrained (factor ~0.48 per iteration: 3.87 / 6.13 at 2 iterations). Now 5 / 5 at 2 iterations
  (4.99999999993; Pro 4.999999999923). mpc1 (all masters bounded) and mpc8 (bounded slave) unchanged. Differential with
  and without the change on the 64 validation-suite mpc inputs: only truss13. test-2026 truss13 back to the default
  iterations (RED rc 1 on 8dd0a9a+). Counts A 61 / B 39 / C 49 / D 76 = 225.
- L55 (2026-11-27) C129. Owner: "sigue", then "adelante" for the variable length of bounda_time only (a fixed larger
  data_length costs data_length x (max index + 1); suite indices reach 4143). Done: database.cc variable_length item
  (dense slot = first 190 values, whole record in db_long; db_dbl/db_len whole, db() GET refuses), bounda.cc copies via
  db_dbl, input.cc record buffers grow. Pro 02-08-2026 runs >= 100000 values; GNU = Pro on 2500 (include), 2600
  (inline), 100000 (t 999.5: 0.456036). New defect found and fixed: the end_data of an included file ended the GNU
  data part (records after an include lost) and include inside a record was refused; include now transparent in
  input_read_string (= Pro). Differential vs fa9d9d0 on 1084 inputs with include / bounda_time: no change (wall clock,
  a parallel tn.tmp race). Tests bounda_time_long1, include_continue1. Counts A 61 / B 38 / C 49 / D 76 = 224.
- L56 (2026-11-27) Round 3 independent verifier (owner: "sigue"): C93, NNSV, ELEMENT-INTPNT-DOF-TEMPERATURE,
  BEAM-UPDATED-LINEAR, C116 (+ norm flag), C124, C127, C128, C129 against 232e30a and the Pro: no blocker. 1030
  test-2026 inputs baseline vs HEAD: every difference traced to an intended item (469 only element_dof /
  element_intpnt_dof displacement slots = ELEMENT-INTPNT-DOF-TEMPERATURE, = Pro). ~60 probes; C128 time-dependent
  bounded master and C129 restart / include in integer records / 50000 pairs = Pro. Advisories: A include page (main
  file needs its own end_data, case kept) documented; B enum numbers in double records -> C150; C distorted quad4
  -> C148 (class B); D tet4 outside -> C149 (class B). Counts A 61 / B 40 / C 49 / D 76 = 226.
- L57 (2026-11-28) C68b (owner: "si, me parece bien" to: lag class D, name/sign as the Pro). Measured on a hex8
  isotropic probe: old evidence = probe without global_element_dof_from_node_dof -yes + opposite sign; Pro dof
  c1his <= 0, sign-insensitive read; Pro hardening lags one step (sigxx -203.746/-213.871/-214.883 at dt
  1/0.1/0.01 vs GNU -214.996 dt-independent = analytic). pc -> c1his, stored -pc; guards cap1_c1his_analytic1 /
  _negative1 (RED: unknown -c1his); test-2014 cap targets -c1his -110.4. Differential on the 5 cap inputs: label,
  sign and time_calculation only. Counts A 61 / B 39 / C 49 / D 77 = 226.
- L58 (2026-11-28) C68c (owner: "vamos" to the local fixed point, option A). Quad4 compression, MC-HS on kapsh:
  default 2 iterations GNU -3.445 vs Pro -5.832 (neither converged; new B item C151); 40 iterations GNU -5.42435
  vs Pro -5.53282: psi(kapsh) of the flow direction used the step-start kapsh (C35 pl_unknowns). stress.cc:
  dir_unknowns for the flow direction, whole return redone with the end kappa/kapsh (max 50, tol 1e-12+1e-10|k|);
  a per-sub-iteration version gave -5.53109 (multi-surface restart). GNU -5.53280 / kapsh 9.95255e-3 = Pro.
  RED/GREEN mohr_coul_hs_flow_kapsh1. Differential on the 38 kappa/kapsh inputs vs 75a1c25: hardsoil and mmchs
  bit-identical; others <= 1e-8 relative on node_dof, global iterations +-1 (examp14, validation_3_kappa,
  membrane_eptzz_total1). Suite 1557 OK / 0 FALLO. Counts A 61 / B 39 / C 50 /
  D 77 = 227.
- L59 (2026-11-28) C61 (owner: "si, perfecto" to class D + guard). Modern-syntax iface_mc probe: elastic
  interface GNU = Pro; sliding interface equal stress, node 6 vely GNU 0.451220 (any iterations), Pro 0.117 /
  0.290 / 0.447 / 0.4512195 at 2 / 10 / 50 / 200 iterations; 10 steps at 200: both 2.25125. Guard
  interface_mc_inertia_slide1 (wrong target rc 1). No code change. Counts A 61 / B 38 / C 50 / D 78 = 227.
- L60 (2026-11-28) C89 (owner: "si. Conviene explicitar cómo imprimimos element_interface_intpnt_strain,
  independientemente de si convergemos o no"). iface_mc_dil analytic -1493.376 for any dt (tau 0, slip 5 plastic,
  opening 5 tan30, left block in series with kn). Pro: = analytic only with gap >= 10; -2971.967 gap 0..0.5, 0 with
  gap -0.01. Cause: gap test on the relative displacement incl. the dilatant opening (+1.393). interface.cc
  dilatant_gap_check: return as closed, closed if post-return strain <= gap. 18 probes -1493.376. RED/GREEN
  interface_mc_dilatancy_gap1/2; iface_mc_dil_1step target -2.97197 -> -1.49338. intpnt_strain: GNU last step,
  Pro accumulated: documented (user group_interface "Output: interface strain records"), new B item C152.
  Incidents: /tmp full (corpus copies of whole test dirs; owner approved deleting them); 319 repo files with mode
  000 (NAS) restored to 664. Counts A 61 / B 38 / C 50 / D 79 = 228.
- L61 (2026-11-28) C2 (owner: "si" to close = Pro + guard). groundflow_interface vs Pro 02-08-2026: gvel 0
  everywhere (dry-zone rule, total pressure limit 0) and equal pres; limit 1.e10: gvelx -1.99960204e-6 in both.
  Old residual = old GNU vs archived dump of another Pro version. Tests groundflow_interface_velocity1/2 (wrong
  target rc 1). No code change. Counts A 61 / B 37 / C 50 / D 79 = 227.
- L62 (2026-11-28) F3-CONDIF (owner: "si"). sfnet temp4/temp5 modern syntax: -empty group xtemp 0 in GNU and Pro
  (4 variants). New: -condif + mesh -follow_material bar 1 -> 2: GNU xtemp 0.5 any dt, Pro 1/0.667/0.571/0.526 at
  1/2/4/10 steps (start-of-last-step geometry) -> D DERIV-MESH-LAG; GNU differentiates unknowns the group does not
  solve (xvelx 1, Pro 0) -> C DERIV-ALL-DOFS; -condif without group_condif_* runs (Pro stops) -> C
  CONDIF-DATA-DEFAULT. Tests derivatives_empty_group1, derivatives_mesh_follow1 (wrong target rc 1). New pages
  derivatives (user/dev). No code change. Counts A 61 / B 36 / C 52 / D 80 = 229.
- L63 (2026-11-28) C41 (owner: "si" to follow the Pro in both). mohr_coul_direct7: explicit iterations GNU = Pro
  bit for bit; Pro default 3 with an active mpc (node_number, +factor, element_group, geometry; mpc_apply -no -> 2),
  2 otherwise (C151 is not this). top.cc mpc_records_active(); stress.cc materi_direct_full_mc lower corner (nu 0
  probe = Pro). RED/GREEN mpc_default_iterations1, mohr_coul_direct_lower_corner1; mpc_default_iterations2 guards
  explicit 2. Differential 86 mpc/direct inputs: 5 tests retargeted to the Pro values (they encoded 2 iterations);
  bounda_direct noise 1e-14; closest3 pre-existing -> new B C153. Counts A 61 / B 36 / C 52 / D 80 = 229.
- L64 (2026-11-28) C39-UPD2. Owner: "si" (copy Pro other/update2.dat), then on the mesh timing "¿pero lo que hace
  GNU ahora no se parece más a lo se trata de hacer (-follow_material) que dejar la malla intacta hasta la última
  iteración como el Pro? ...", "me preocupa en algun situación. Imagina una ménsula horizontal con carga puntual
  PERPENDICULAR a la ménsula en el extremo ...", "me parece bien. Lo que no sé es si recuperar el 0.16% de
  diferencia mejora la solución realmente". Cause: mesh -follow_material + force_edge_normal_factor 0.5-0.1y taken
  at the moved y (end moment -> net axial force -1e6*u). Pro: force_edge_factor / force_edge_normal_factor at the
  reference coords (rigid probes), force_volume_factor current (unchanged), force_edge_water depth at the reference
  (GNU current -> D WATER-EDGE-REFERENCE); force_edge dead, force_edge_normal follower in both. area.cc
  edge_factor_coord(). Mesh moved per iteration kept (A F3-INSTEP): dt sweeps, same limit, GNU error 0.362 vs 0.385
  (end moment) and 0.011 vs 0.044 (tip load) at dt 1e-2. update2 veliy 12.2838 (Pro 12.2428); quad9 residual -> B
  C154. Differential: mlx1 unchanged. materi_displacement probes (factor 1+y, sinking block): -total_linear unchanged
  (= Pro 1e5); GNU-only -updated_linear + materi_displacement (F3-ULDISP) 70565 -> 100664, the run without the
  displacement dof gives 1e5 (0.66% left, not explained). Counts A 61 / B 36 / C 52 / D 81 = 230.
- L65 (2026-11-28) K15. Owner: "investígalo ahora. ¿El -6.932 es un artefacto o es que de nuevo GNU tiene sentido
  físico y el Pro pone a 0 de forma espúrea? ¿sigue siendo más preciso o al menos más físico GNU o en esta ocasión es
  mejor Pro?", then "si, me parece bien". mohrcou2: GNU also 0 since C100 (row stale, test not in the suite); with
  global_element_dof_from_node_dof -yes GNU = Pro -6.93198; GNU nodal -10 with element 0 = incremental stress recovery
  (STRESS-RECOVERY-BIRTH root, Pro more physical). validation_14_pass1 = Pro 1.1e-4. validation_3: 10 iterations ->
  strains = Pro 5e-4; nodal kap +15% at plastic-zone edge = clamp of the incremental recovery every step (dof.cc);
  no clamp -> edge = Pro 1e-4, node 13 negative where Pro 0. Fix: absolute kap recovery + clamp (materi/general/dof/
  elem). kap = Pro 1.4e-4; kappa_ip_state1 kap = Pro. Differential 35 inputs: kap of validation_3_kappa,
  kappa_ip_state1; ho_mech3 (GNU-only control_mesh_new_mesh) force 17613 -> 17583 (target 22000 fails before and
  after); node_rhside of the kap slot; derivative noise < 1e-10. Counts A 61 / B 35 / C 52 / D 81 = 229.
- L66 (2026-11-29) K18. Owner: "si" (copy validation_11, force6, interface_patch from the Pro corpus to the
  scratchpad; no includes). disk1 = Pro 1e-8; force6 sigzz = Pro; validation_11 GNU 8.6118e7 (target 8.59e7 +/- 3e6
  passes; audit 6.09e7 stale), node_dof = Pro, post point = linear interpolation of nodes 60/61 (PPD, A);
  interface_patch: Pro not converged at the default 2 iterations (rhside 6.7e-3), 50 iterations = GNU (C61, D).
  Guard test-2026 disk_axisym_refine1. Counts A 61 / B 34 / C 52 / D 81 = 228.
- L67 (2026-11-29) K19. Owner: "si, claro" (copy update1 from the Pro corpus to the scratchpad; no includes).
  elasti1 eptyy 3.0, incnav2 stress 0, update1 sigxx 0 / sigyy 1: node_dof = Pro in all three; the audit values
  (3.4375, -0.142) are stale. Guards updated_uniaxial_stretch_strain1, navier_stokes_uniform_flow_stress1,
  updated_rigid_rotation_stress1 (pass on GNU and Pro). Counts A 61 / B 33 / C 52 / D 81 = 227.
- L68 (2026-11-29) DMG-UPD. damage bar -updated without materi_displacement, load and load + hold: eptxx 6.0e-4,
  sigxx 85598.32178, dam 0.9939032534 = Pro (old 5.99823e-4 stale). Guard damage_stress_updated1; the unregistered
  damage_stress1/_hold1/_3d1 added to build_safe. Counts A 61 / B 32 / C 52 / D 81 = 226.
- L69 (2026-11-29) C117. Owner: "si" (implement the fix). Cause: the viscoplastic return restarted with lambda 0
  while f > 0 after a converged fixed point, adding dt*lambda again (flow about doubled; dt -> 0 eppxx -0.668 for any
  alpha). Pro follows the fine-step law integration (p = |sigma|/3). Fix stress.cc: converged visco return ends the
  step. = Pro 1e-6 at dt 0.1/0.01/0.001; limit1/2 and name3 targets -> Pro. Tests rate1/2 RED/GREEN. Residual
  large-step alpha 1 case (GNU -1.0117, Pro unconverged) stays B. Counts unchanged (226).
- L70 (2026-11-29) C135 + C154. Owner: "impleméntala y cerramos también C154"; for the normal load: "usa el esquema
  A, es más físico". Cause: quadratic sides used the chord / two flat corner triangles (map1 lost ~6.5 %) and the
  chord normal (no load on a curved hex27 face). Fix area.cc quadratic_side_integrals: 4 (4x4) Gauss points on the
  curved side; force_edge w_k = Pro 1e-10 (quad9 edge, hex27 face, map1 disz -1.901754e-05); force_edge_normal =
  p*int(N_k n dA), exact resultant (Pro 1.027 on the dome: new D row C135-EDGE-NORMAL). C154: 12.2290 vs Pro 12.2428,
  O(dt) gap, same limit -> A FOLLOW-MATERIAL-ITERATION. Tests force_edge(_normal)_quad9/hex27_curved1 RED/GREEN.
  Differential 12 corpus inputs with quadratic elements + side loads: only these and follow_material_end_moment1.
  Suite 1587/0. Counts B 30, D 82, total 225.
- L71 (2026-11-29) C136. Re-measured: old values were 2 steps; -no drifts with steps in both programs (hex27
  column, constant gravity: GNU limit -0.0200737, Pro -0.0199184, -yes -0.0193006 any steps). Pro -no nodal =
  lumped projection sum(Nw sigma)/sum(Nw) (exact quad4, hex27 corners; mid-node rule unidentified). Owner: "pero no
  acabo de entender el porqué del error ... Si tengo los valores en los nodos, los valores en cualquier otro punto
  están determinados" -> explained: sigma = D B u is discontinuous, nodal projection not invertible (quad4 sigyy
  -14.75/-4.79 -> -10.98/-8.86). Owner: "si recuperamos las tensiones en los puntos de integración a partir de los
  desplazamientos nodales del elemento obtenemos mejores aproximaciones" (= -yes); proposal "proyectar la historia de
  los puntos de integración a los nudos, hacer el mapeo y volver a llevar la historia a los nuevos puntos de
  integración" = existing -yes + control_mesh_map behaviour (mesh_map.cc ELEMENT_DOF_INITIALISED 0;
  control_mesh_map1 -yes = Pro). Owner "me parece mejor" -> class A. Guard global_element_dof_apply_steps1. Counts A 62,
  B 29, total 225.
- L72 (2026-11-29) C144. Owner asked "para qué sirve -no" -> only memory in large linear one-step runs (user page
  line added, owner "sí, agrega la línea y sigue con C144"). Plastic cantilever step sweep: -yes GNU = Pro,
  converging (-0.0739 .. -0.1788); -no neither converges (GNU -0.0709 .. -0.0825, Pro -0.0600 .. -0.0562). Owner
  "si": merged into A C136-GEDA-NO-NODAL. Guard global_element_dof_apply_plastic1. Counts A 62, B 28, total 224.
- L73 (2026-11-29) C14 (LIMITATION). Owner: "no, perdona, Quería decir que seguimos con c14". quad9 curved top: Pro
  node_normal node 7 (0.7498,-0.6616) matches no consistent rule and differs from its own node_force_edge_normal
  (0.6247,-0.7809); GNU consistent (0.8742,-0.4856). Straight probes = Pro 5e-13. node_boundary/element_boundary
  already exist (mesh_boundary). Owner "me parece bien": class D C14-CURVED-NORMAL + print node_normal (NODE_NORMAL,
  area.cc element_normal_set). node_boundary/element_boundary with automatic normal and global_normal on demand.
  Test node_normal2d_curved1 RED/GREEN. Counts B 27, D 83, total 224.
- L74 (2026-11-29) C22. Owner consent "si" to copy other/hypo12 (scratch only). GNU -143.4945 / -143.4940 at dt 1e-4 /
  1e-5 (converged); Pro -143.4948 / -143.4030 (target is a dt 1e-4 Pro value). Owner "si": class D C22-HYPO12-DT.
  Early-path diff -> K14 (hyhis3). Counts B 26, D 84, total 224.
- L75 (2026-11-29) C46c. Owner: "¿no es más fácil lanzar internamente un problema 3D en el que la malla resulte de la
  extrusión 3D o la rotación del problema original?"; Pro measured (rotate1, consent "si"): mesh + node_dof only, groups /
  bounda / controls dropped, time 0, wrong axis nodes. Owner: "vamos por ahí. Lo del Pro, sinceramente, me parece un poco
  chapuza"; "esos registros son los que deben generarse automáticamente"; "así sí". Implemented as the feature
  `odd/tasks/c46c-rotate3d.md` (rotate3d.cc + area.cc prism6 faces); class D C46c-ROTATE-SWEEP; new BACKLOG C155
  (axisymmetric edge load lumped at the node radius). Counts B 25, D 85, total 224.
- L76 (2026-11-30) C58. Owner: "vamos con C58". Pro restart probes (scratch c58): contact-spring force history kept
  by both (-0.867347 vs fresh -0.357143); damage: Pro restart = fresh run (sigxx 3852657.68538), GNU kept the damage
  effective stress (11557973.0561, 3x) -> restart.cc zeroes element_intpnt_materi_stress_effective (RED/GREEN
  control_restart_damage1); Pro has no tendons (GNU keeps the history, as the truss force); Pro number_timesteps =
  steps of the last control_timestep index (not a restart reset) -> new class B C156-STEP-COUNTERS replaces the C58
  row. Counts unchanged (B 25, total 224).
- L77 (2026-11-30) K14 ISA. Owner: "me gustaría saber cuánto se prevé que costaría implementar ISA", then "encaremos
  ISA. Estamos cerca de la convergencia con divergencias pactadas, no vamos a dejar esta deuda sin intentarlo", then
  (eacc rate) "probamos publicada y decidimos luego". Feature document odd/tasks/isa-hypo.md. ISA computed for von
  Wolffersdorff (scheme measured on the Pro: whole-step ISA state, end-state stiffness, two stress substeps); new class
  B rows ISA-EACC-RATE (Pro eacc ~10x the published rate, decision pending) and ISA-REYIELD (open). Counts B 27,
  total 226. Remaining K14: hyhis1 alignment, hypo9 (basic Masin ignores the intergranular strain), hypo12 hyhis3.
- L78 (2026-11-30) K14 ISA decision. Owner: "ISA-EACC-RATE: ahora tenemos la versión publicada, la mantenemos. Es una
  divergencia tipo D. ISA-REYIELD: seguramente al acumular más rápido eacc puede ser que también el flujo plástico se
  acumule. En todo caso convergemos prácticamente a valores de Pro. La velocidad es secundaria, y creo que nosotros
  somos más fieles a la teoría. ¿seguimos con K14?" Both ISA rows moved to class D (B 25, D 87, total 226). Next: K14
  residuals (hyhis1, hypo9, hypo12 hyhis3).
- L79 (2026-11-30) K14 `hypo9`. The basic Masin kernel ignored `group_materi_plasti_hypo_strain_intergranular`
  (silently). Implemented Niemunis & Herle on the Appendix-C rate (masin_basic.c mb_rate_igs, delta in the same RK3
  substeps). Pro probes (own one-quad4 variants of hypo9): m_R has no effect at rho = 1 in both; with a 5e-4 strain
  step (5 R) the Pro depends on the step (1/10/100 steps: -102.700/-103.137/-103.367) and converges to the GNU
  (-103.383/-103.393/-103.393): it integrates one substep per step (hyhis1 = dt). New class D row MASIN-IGS-STEP
  (D 88, total 227). hypo9 -231.834 (Pro -231.811, target -231.81 +- 0.1). Test
  group_materi_plasti_hypo_masin_intergranular1 (RED base -102.561). Finding for hyhis1: the Pro value is its own
  substep (= the step), so storing dt in the GNU would misreport the GNU substep; decision asked.
- L80 (2026-11-30) K14 hyhis1. Owner: "subpaso real". hyhis1 keeps the substep the GNU uses (basic dt/32, clay
  adaptive); class A row HYHIS1-SUBSTEP (A 63, total 228). Remaining K14: hypo12 hyhis3 (Pro 74297, GNU 157632) and
  the hypo3 hyhis slots (deferred, F4 T6f LOW queue).
- L81 (2026-11-30) K14 hypo12 hyhis3. Pro probe: the Pro reports the tangent of the stress update (hypo9 basic with
  IGS 93262 = about m_T L; clay hypo12 74297 = about m_T L with m_T = m_rat m_R); the GNU reported the HCEA ddsdde
  (m_R L, 157632). Now central differences of the kernel update (+-1e-8): hypo12 75656 (Pro 74297), hypo13 unchanged
  (24308, Pro 24250); short variant t 0.01: 64879 (Pro 62301, base 133683). Cost hypo12 1.0 -> 2.4 s (hyhis layout
  only). Test group_materi_plasti_hypo_masin_clay_stiffness1. K14 left: hypo3 hyhis slots (deferred, F4 T6f LOW).
- L82 (2026-11-30) INTPNT-H-LENGTH. Owner: "si, adelante". Explorer map: db() core, the .dbs writer and the input
  reader size by data length; create_element copied every element record through a 190-value buffer (mirror and
  duplicate); user-named readers (control_print_data_versus_data, data_copy, post_integrate, ...) GET into 190-value
  buffers. Route: variable_length for element_intpnt_h (C129: dense 190, whole record in db_long, GET of a longer
  record stops with an error), create_element copies each record by its own length. Hex27 h = Pro to 3e-13. Found:
  mirror / duplicate of a hex27 aborted already on the base (element_matrix_unknowns 11286, element_matrix_values
  5643); the Pro stops with "assertion failed" on a duplicated hex27 group (own input and element_intpnt_3d1 +
  duplicate; tet4 group runs): class D HEX27-COPY-ASSERT (B 24, D 89, total 228). Seen, not changed (same on the base):
  a tet4 -maximal group duplicated to group 7: the Pro copy keeps 5 points, the GNU copy shows 1 point (the group 7
  rule); element_intpnt_coord/detf/dof_average are not written by the GNU.
- L83 (2026-12-01) Owner: "¿por qué no convergemos en esas dos diferencias? no parecen complicadas", then "si".
  Pro probes (scratch ia): element_intpnt_coord = sum h x node coordinates; _detf = 1 + div u (12 digits on a
  distorted quad4), + u_r/r axisymmetric, 1 without materi_displacement, none for interfaces; _dof_average = plain mean
  of element_intpnt_dof (not volume weighted). Duplicate + one more step: the Pro integrates the copy with the new group
  rule (npoint 1, element_intpnt_dof 12 values); its 5-point print right after the duplicate is the copied record:
  class D INTPNT-DUPLICATE-PRINT (D 90, total 229). Found: the GNU 1-point h of the copy was followed by the stale copy
  (DBL_MAX inside, also on the base): db() PUT left the tail of a longer record and db_len bisects for the
  terminator; fixed by clearing the tail. Records set in element_intpnt_set and before a full database print (not without
  unknowns: the first suite failed 8 mesh tests on a 0-length PUT; the Pro writes no intpnt record there). Suite
  1632 OK, runs 226/226; differential vs HEAD 0 diffs on 76 + 8 dbs.
- L84 (2026-12-01) C84-REFUSE. Owner: "Si" (next item), then on the beam end moment: "si, efectivamente". Pro
  probes (scratch c84): the old beam_error1 Pro beam carried 0 because its ends rotate freely (pin-pin, no axial
  stiffness); cantilever probes: Pro adds the beam end forces, not the end moments (2D 0 1 0, 3D 0 1 1 0 0, truss-beam
  2 1 0); exact and quad4 cantilever (Pro = GNU) 0 1 -1. GNU now adds beam/truss-beam end forces and moments (class D
  C84-BEAM-MOMENT, D 91, total 230); C84-REFUSE narrowed to contact springs and interfaces. Inclined 30 deg beam
  verifies the axes rotation. beam_error1 renamed beam_strip1 (targets normal 100, shear 10 only). Found, not
  changed: in 2D the GNU maps -rotx/-roty onto rotz (database.cc), so the Pro pattern bounda_dof -all -rotx -roty
  clamps rotz; the Pro keeps rotx roty rotz in 2D (strip probe: GNU beam carries force, Pro 0; moment -20.66 vs -40).
  Tests element_intpnt_coord_detf1, _detf_nodisp1, _duplicate_step1, _duplicate_last1: RED on base3, GREEN.
- L85 (2026-12-01) ROT2D-OUT-OF-PLANE. Owner: "si, ábrelo". Pro 2D cantilever probe (scratch rot2d): with
  bounda_dof -all -rotx -roty the Pro leaves rotz free (tip disy 3.3333e-5, rotz 5e-5, exact); GNU clamped rotz
  (2.0833e-6, 0). Fix: rotx/roty registered in 2D (beam_rotation) as names without a dof (database.cc), skipped in
  bounda() next to -veln; the db_number() alias onto rotz removed. GNU = Pro on the cantilever and on
  post_element_force_2d_beam_strip1 (moment0 -40 now a target). New test beam_2d_rotxy_free1 (negative target check rc 1).
  No DIVERGENCES row (= Pro); counts unchanged.
- L86 (2026-12-01) C120. Owner: "si". Pro sweep on the _visco1 relaxation (scratch c120, our own test input):
  hyhis3 = |M| with delta_ik delta_jl in L (deviatoric norm 8 alpha^2) and the h:D >= 0 branch at D = 0 (rho 0:
  108.63 = 5|L'|). GNU fixed in niemunis_visco_rate (branch >=, size with the unsymmetrised identity; mm and M:D
  unchanged). = Pro to 1e-4 on relaxation, oedometric loading/unloading, simple shear. Tests _stiffness1/2 RED on
  base4, GREEN. C120 row removed: B 23, total 229. Noted: Pro hyhis2 -3.45e-4 at isotropic stress, GNU ~0 (not
  investigated); nu 0.4 (b2 < 0) refused by the GNU = existing class D NIEMUNIS-VISCO-B2.
- L87 (2026-12-03) C140. Owner: "t13, por supuesto. Falta ya poco", then "si" (C140 first). Pro pure shear probe
  (scratch c140, the interface_convert_2d_default1 mesh with the top moved 0.01 in x): Pro shear 0.6111111, GNU 0 0.
  Cause: the round-off normal strain (4e-17) is above the default gap 0, so the GNU opened the interface. Pro opening
  tolerance measured with small top openings: closed at a normal strain of 9.2e-13 (size 1) / 7.9e-13 (size 10), open
  at 1.0e-12 / 1.2e-12: absolute 1e-12. Fix: interface.cc INTERFACE_OPEN_TOLERANCE 1e-12 added to the gap. Tests
  interface_shear_closed1, interface_open_tolerance1 (RED on the base), interface_open_tolerance2 (open, guard).
  Suite 1642 OK, 0 FALLO, runs 226/226; differential vs the base binary on the 67 tracked inputs with an interface:
  0 dbs / rc differences (version and time lines excluded). C140 row removed: B 22, total 228. Not re-run: the
  3-element chain of the C50 verifier (input not kept).
- L88 (2026-12-03) C153. Owner: "si". Pro probes (scratch c153): other/mpc8 (user tie, slave node 1 velx prescribed 0)
  Pro node 1 0, node 2 0.5, force 0.5 (its target; GNU 0.875 0.875 0.125: the GNU fails that Pro target); closest3
  Pro nodes 8 9 10 = 0, GNU tied them. Rule: a tie whose slave dof a direct bounda record prescribes is inert, for every
  mpc class (before: only -veln ties). mpc.cc mpc_node_apply: direct = bounded and not bounded by a tie of this pass;
  the flags set by value-constrained ties are cleared at the start of each pass (mpc_value_applied), so the post-solve
  re-sync does not read them as direct. Tests mpc_slave_prescribed1, mpc_element_group_prescribed_slave1 (RED on base,
  Pro meets both). Suite 1644 OK, 0 FALLO; differential on the 66 tracked mpc / -veln inputs: only closest3 changes,
  now = Pro to all digits. C153 row removed: B 21, total 227.
- L89 (2026-12-03) C146. Owner: "si". Pro probes (scratch c146, bar2 with indices 0 and 12, two steps each):
  -separate_index -> x_0.dbs (t 1), x_12.dbs (t 2); -separate_sequential -> x_0000..x_0003.dbs (t 0.5 1 1.5 2); -yes
  is an input error in the Pro (GNU keeps it: new class C PRINT-DATABASE-YES); manual 6.265 "input_file_name_6.dbs".
  print_db.cc print_database maps both switches onto the -yes contents with those names. Tests
  control_print_database_separate_index1 / _sequential1 (pv_case; RED: tn.tmp only). Suite 1646 OK, 0 FALLO;
  differential on the 62 tracked inputs with control_print_database: existing .dbs and tn.tmp unchanged, the 27
  -separate_index inputs gain their <base>_<index>.dbs (the base printed nothing into an empty tn.tmp). New user and
  developer pages control_print_database.md; SEGUIMIENTO registry rows for C140, C153, C146. Counts: B 20, C 53, total 227.
- L90 (2026-12-03) C156. Owner: "claro. Esta parece sencilla". Pro probes (scratch c156; the manual lists none of the
  records): indices 0 (2 steps), 5 (no time step), 12 (3 steps) with -separate_sequential prints: steps 1 2 2 3 4 5,
  timesteps 1 2 0 1 2 3 (reset when an index is entered, also without control_timestep; increment before the prints);
  control_timestep_iterations 4 / 1 / default -> number_iterations 4 / 1 / 2; 10 + 5 steps with control_restart
  15 / 5 / 15; no time step at all: number_timesteps 0, number_timesteps_total 0, no number_steps. GNU: three new
  external records (tochnog.h / tochnog-mod.h / database.cc), NUMBER_ITERATIONS made external, counters in top.cc
  step_start / step_close; all probes = Pro. Tests number_steps_counters1/2 (RED: no counter). Suite 1648 OK, 0 FALLO;
  sample differential (44 test-2026 inputs): only the number_* lines added. Pages number_steps.md. B 19, total 226.
- L91 (2026-12-03) VG-SUCTION-DOF. Owner: "si. Me parece correcto lo que hace Pro, ¿no?". Checked: manual 2.4.2
  defines phi_p = -p/(rho g) with p the total pore pressure; the pres dof is the head, so a hydrostatic column
  with a uniform head must desaturate with height; Pro is right. Pro probes (scratch vg): columns of 3 / 4 quad4,
  head -20, rho 2, g -10: S 1 / 0.99963 / 0.99482 / 0.98753 (3 el.). Reconstructed rule: p = h - rho*g*z at the
  point, no total-pressure-limit cap, S = Ssat for p <= 0, nodal S = sum(volume*h*S_ip)/sum(volume*h). GNU
  groundda.cc computes p at the point; groundfl.cc + general.cc recover the gsat dof (the numerator takes the old
  NODAL value: with the IP-interpolated old value the dof drifted over steps, S 1.00087). All saturation probes =
  Pro to 12 digits; test-2014 groundflow_vangenuchten: Pro S 1, pres -5 linear (old target 0.7364 was GNU-only).
  Pro needs post_calcul -groundflow_pressure -total_pressure (class C VG-POST-CALCUL). Under real suction the
  relative permeability differs (2-el. steady column node 3 pres 1.91 GNU vs 0.85 Pro; Pro converged; manual
  Mualem reproduces GNU, no tried variant reproduces Pro).
- L92 (2026-12-03) Owner: "si, investigamos luego la permeabilidad relativa". Saturation closed = Pro, new class B
  VG-KREL, VG-SUCTION-DOF narrowed to the vertical-stress permeability and interface crack terms. Test
  groundflow_vangenuchten_column1 (RED on base, GREEN); differential on 40 groundflow inputs: only
  groundflow_vangenuchten changes. Suite 1649 OK, 0 FALLO; audit REVIEW 60. B 20, C 54, total 228.
- L93 (2026-12-03) C152. Owner: "Sí. Esto ya lo hemos tratado. Dijimos que podíamos seguir a Pro, pero identificando
  perfectamente qué escribimos, o bien generar en el momento de escribir ambos datos". Proposed: Pro records
  accumulated + GNU-only element_interface_intpnt_strain_increment (no repo test reads the two records).
- L94 (2026-12-03) Owner: "vamos con eso, perfecto". Pro probes (scratch c152, bar2 interface between two quad4,
  compression + shear, indices 0/5/10 with -separate_index): accumulated -2.0e-4 / 3.33e-4 at index 5, -3e-4 /
  5e-4 at the end; control_reset_interface_strain at 5: -3.333e-5 at 5 [reset counts from the START of the reset
  step], -1.333e-4 at 10; control_reset_interface: Pro stress -0.1444 / -0.2444 vs GNU -0.2 / -0.2333 [GNU resets
  at the step close] -> new B RESET-INTERFACE-TIMING. GNU interface.cc: accumulated = VERSION_NORMAL step start +
  increment, written to VERSION_NEW only; new record ELEMENT_INTERFACE_INTPNT_STRAIN_INCREMENT; data.cc resets copy
  the increment into the accumulated records. All probes = Pro, iface_mc_dil 1.393376 / 2.5,
  control_restart_interface_history1 -1.5e-3 / 7.5e-4. Tests interface_strain_accumulated1, interface_strain_reset1
  (RED on base, GREEN). Differential on 70 interface inputs: only the strain records. Suite 1651 OK, 0 FALLO; audit REVIEW 60. B 20, C 55,
  total 229.
- L95 (2026-12-03) Owner: "si, vamos con C141". Re-measured (scratch c141, two stacked prism6 + converted tria3
  interface): GNU -0.947, Pro -1.266. The prism6 SOLIDS differ without interface (class A C75: GNU interior points,
  Pro triangle corners). With the prisms split into tet4 the interface = Pro to 1e-10, except the shear components
  (axes rotated 90 degrees): Pro t1 = (c0-c2)/|c0-c2| on triangular faces (13 orientations, confirmed by its
  element_interface_direction), GNU took c1-c0; kt1 != kt2 changes the displacements. Quad faces already equal.
  Fixed interface.cc (tangent = -e2 for -prism6). Tests interface_prism6_tangent1/2 (RED rc 1 on base, GREEN).
  Differential on 24 3D interface/prism6 inputs: only element_interface_intpnt_direction of two prism6 inputs.
- L96 (2026-12-03) Owner, on 531 repo files found with mode 000 on the NAS NFS mount: "restaurala. Está pasando
  continuamente. Hay que dejar un fichero de diagnóstico para abrirlo en otro nodo y diagnosticar". Restored with
  chmod u+rw,go+r (538 files, 0 errors); diagnostic ../DIAG-NAS-PERMS-000.md + file list. Suite 1653 OK, 0 FALLO; audit REVIEW 60. B 19,
  C 55, total 228.
- L97 (2026-12-04) Owner: "si, cuéntame" (C145). Reproduced: node 7 only in partially deleted elements has a zero
  solver diagonal; GNU regularized with 1e-8 (vely -8.8e9), Pro with dt (dv = load/dt, dt 0.05/0.1/0.2, E 1000/2000).
  Further probes: Pro leaves a stiffless dof unchanged in iteration 1 of every step (also without deletion, E = 0 group),
  resets its velocity in the first step of a later control index, skips iteration 2 of the step that freezes the
  released load, defaults to 3 iterations with control_mesh_delete_geometry; and GNU froze the released load on the
  step predictor (2 x stress force; deletion after a loaded step: node 3 disx 0.0623 against 0.2009).
- L98 (2026-12-04) Owner: "sigue investigando la primera iteración de Pro", then "mejor converger a Pro, creo. En este
  caso tiene sentido físico lo que hace, y lo que no podemos hacer es ofrecer soluciones que no cumplen equilibrio."
- L99 (2026-12-04) Implemented (so.cc, so_bicg.cc, elem.cc, top.cc): 19 Pro probes equal to 5e-10. First suite run:
  8 FALLO (velocity reset also hit the temperature of an empty node and the initial velocity of the first control);
  reset restricted to velocities after an earlier solved control. Tests delete_gravity_stiffless1,
  delete_released_load_state1, stiffless_dof_control_start1. B 18, total 227. NAS mode 000 recurred (622 files),
  restored, ../DIAG-NAS-PERMS-000.md updated.
- L100 (2026-12-04) Owner: "si, analiza ventaja del Pro o si nuestra divergencia es positiva o negativa" (C147), then
  "si, reclasifica a D y añade el test". Quadratic patch test (scratch c147): quad9 master GNU = Pro = exact; tria6
  master GNU exact, Pro velx error 1.25e-4 (linear corner tie). No code change; tests mpc_element_group_quadratic_master1
  / 2. B 17, D 92, total 227.
- L101 (2026-12-04) Owner: "si, analiza" (C148), then "si" to converging. Ten Pro probes (scratch c148): Pro accepts a
  node outside a quad4 / quad9 / hex8 master when its distance to the element is below eps_iso times the shortest
  neighbouring node spacing (unit 1, parallelogram 1.5, scaled x10 -> 10, quad9 0.5) and ties it at the closest point
  (Pro iterative, within 5e-5); GNU accepted half the window (|iso| <= 1+eps) with the clamped iso location (7e-5 off).
  mpc.cc mpc_inside_weights: exact iso inside, mpc_closest_tensor + window outside, containing element wins. Same node
  sets in all ten probes. Tests mpc_element_group_eps_iso5 / 6 / 7. Tria3 window residual (Pro 7.5e-4..9e-4, GNU 1e-3)
  -> class B C148-TRIA3-WINDOW. B 17, D 92, total 227.
- L102 (2026-12-04) Owner: "si" to analysing C149 + C148-TRIA3-WINDOW together, then "si" to tria3 = Pro and tet4 with
  the consistent rule (Pro tet4 -> class D). Pro probes (scratch c149): tria3 window = |P - Q| < eps x shortest edge,
  Q = barycentric point with negatives zeroed and renormalized (5025 probes exact, factors 2e-7); tet4 Pro uses
  unsigned volumes for L1..L3 (L4 = 1 - sum), same window (3000 probes exact): mirrored nodes, half window. mpc.cc
  mpc_inside_weights linear simplex branch. Tests mpc_element_group_eps_iso8 / 9 (RED observed). B 15, D 93, total 226.
- L103 (2026-12-05) Owner: "si, perfecto" to VG-KREL -> class D and the default krel floor 1e-4 = Pro. Pro probes
  (scratch vgk): saturated + VG element pairs in series, krel = head-drop ratio = exp(-c(gl,gn) ga phi_p), c irregular
  (gn >= 4 almost no reduction), independent of Sr/Ss/dt/size; Pro default floor 1e-4 (GNU 0). groundda.cc default
  eps_permeability 1.e-4. Test groundflow_vangenuchten_krel_floor1 (RED rc 1 on the base). B 14, D 94, total 226.
- L104 (2026-12-05) Owner: "si" to opening the mixed-group nodal saturation difference as a new class B item.
  Probes vgk/mx1, mx3, mx10: transient only (both tend to the formula value); GNU node of the saturated element stays 1,
  the Professional relaxes it and couples the nodes. Class B row VG-GSAT-MIXED-GROUPS (LOW). B 15, D 94, total 227.
- L105 (2026-12-05) Owner: "investígalo", then "clase D, claramente". Pro rule exact (scratch vgs, unit-vector
  matrix): lumped projection node = sum(w N s_ip)/sum(w N), s_ip = formula in VG elements, interpolated current nodal
  value elsewhere, applied iterations + 1 times per step, also without VG / with the law off. Not followed; test
  groundflow_vangenuchten_mixed_groups1 pins the GNU rule. B 14, D 95, total 227.
- L106 (2026-12-05) Owner: "si, VG-SUCTION-DOF". Pro probes (scratch vsd): permeability_vertical_stress uses per
  integration point the last-axis normal component of the point's own materi stress (effective), |.|, no head, any
  gravity direction / group_type order, 3D sigzz. groundda.cc + materi.cc thread-local point stress + elem.cc materi
  before groundflow. Tests groundflow_permeability_vertical_stress1-3. Interface crack term: Pro inert (scratch itp,
  identical dbs); side finding: GNU interface closes under pore pressure (-0.0035 vs Pro +0.0075). Decision pending.
- L107 (2026-12-05) Owner: "clase D" (crack term of group_interface_groundflow_total_pressure_tension). Check before the fix: the GNU term was dead (scalar strain_eff never assigned) and acted as a flow source on the pressure rhs, not as a pressure.
- L108 (2026-12-05) Owner: "si solo documentamos D pero no divergemos con lo que hemos detectado no es D. ¿cuesta mucho implementan la presión?"
- L109 (2026-12-05) Owner: "si". interface.cc: per opened pair (strain_eff_ip > strain_normal_minimum) P = larger |.| of static g*rho*(H - z) (<= 0) and the pair pore pressure (groundflow_phreatic_coord), added to the normal stress in the rhs assembly; old flow-source term removed. Test interface_groundflow_total_pressure_tension1 (analytic 0.0035 / -0.00075 / 0.0005, RED on the base). Differential on 42 interface inputs: identical. Side finding (continuum pore pressure loads a closed interface) left as candidate B in BACKLOG VG-SUCTION-DOF.
- L110 (2026-12-05) Owner: "si, abre e investiga". Pro probes (scratch ipc): continuum pore pressure only in -groundflow groups (manual 3193); -groundflow interface faces carry the pair mean total pressure, open or closed; recorded interface stress = contact. GNU: every -materi group, interface none. Opened class B GF-PORE-PRESSURE-GROUPS, decision pending.
- L111 (2026-12-05) Owner: "si, convergemos al Pro". groundfl.cc group_type_has(); materi.cc pore pressure only in -groundflow groups; interface.cc -materi -groundflow interfaces carry the pair pore pressure open or closed (crack record overrides when open; no -materi: none, Pro groundflow_interface_velocity2 strain 0). Tests groundflow_pore_pressure_groups1 (Pro), groundflow_phreatic_only1 new target (now = Pro), crack test re-derived. Differential 99 inputs: only these three.
- L112 (2026-12-06) Owner: "si, RESET-INTERFACE-TIMING". Pro probes (scratch rit): both interface resets act once, before the first step of their control index (GNU: at the close of every step of it). top.cc step_start calls control_reset_interface when first_of_control; data.cc zeroes strain history + accumulated strain output. Tests interface_reset_timing1-3 (= Pro, RED on the base); Pro tests interface7 / interface10 now = Pro; creset_iface target = step increment.
- L113 (2026-12-06) Owner: "si" (STRESS-RECOVERY-BIRTH). Pro probes (scratch srb): -method1 column front node -2.5 (GNU -2.625), group_time pair -1 (GNU -1.25). group.cc element_recovery_birth(); general.cc past nodal stress 0 and materi.cc whole stress for a born element (incremental recovery only). Tests mesh_activate_gravity_method1_strain_total1, group_time_stress_recovery1 (RED base). Differential 532 materi_strain_total inputs identical. Global absolute recovery measured: 16 inputs change (mohrcou2 -10 -> 0 etc.), Pro rejects them; residual B STRESS-RECOVERY-INCREMENTAL.
- L114 (2026-12-06) Owner: "si, venga" (STRESS-RECOVERY-INCREMENTAL). Pro probes (scratch sri): group_time death, stacked pair middle node GNU 0 vs Pro -0.5; three quad4 nodes 4/5 differ; -updated / -updated_linear already = Pro. group.cc node_recovery_death(); general.cc / materi.cc absolute form per (element, node) in the death step. Tests group_time_stress_recovery_death1/2 (RED base). Differential 12 group_time inputs: only the new tests. Row stays open (global absolute recovery, no oracle).
- L115 (2026-12-06) Owner: "sigamos" (METHOD1-VELI-ACTIVATION). Pro probes (scratch mva): strict time > start without tolerance (0.1 > 0.3*1/3 in; exact 0.25 out; accumulated 0.01 x 25 = 0.25000000000000006 in). mesh.cc tolerance removed. Tests method1_step_end1 (RED), _end2, method1 node 11 veliy. Differential 6 -method1 inputs: nearer the Pro. Residuals B METHOD1-MACRO-ROUNDING (GNU macro coords centre-based round-off: nodes 5/7 one step early) and STRAIN-RECOVERY-BIRTH (nodal eptyy at a birth, gt1 -1.25e-3 vs Pro -1e-3).
- L116 (2026-12-06) Owner: "venga, vamos con ello" (STRAIN-RECOVERY-BIRTH). Pro probes (scratch stb): birth pair eptyy/epeyy GNU -1.25e-3 vs Pro -1e-3, death pair 0 vs -5e-4. general.cc past 0 and materi.cc old+inc for ept/epe/epp and the per-model plastic strains (no IP state: 0 at birth, old_epp at death). Tests group_time_strain_recovery_birth1/death1/plasti1 (RED base). Differential 18 group_time/-method1 inputs: strains = Pro. New B EMPTY-NODE-VELI (Pro keeps veli of dead-group nodes).
- L117 (2026-12-06) Owner: "adelante. Recuento?" (EMPTY-NODE-VELI). bounda.cc node_dof_empty_apply keeps veli like the displacement (Pro d1/d2 death pairs). Targets in group_time_stress_recovery_death1/2 (RED base). Differential 13 inputs: only the death tests. Class B count 12 (total 227).
- L118 (2026-12-06) Owner: "empecemos por las que dependen de medir en el Pro" (METHOD1-MACRO-ROUNDING). Six candidate roundings as explicit 17-digit meshes against 4 Pro -method1 macro columns (scratch mmr): only (centre-L/2)+i*(L/(n-1)) matches. macro.cc changed. Tests method1_macro1, method1 nodes 5/7 (RED base). Differential 50 macro inputs: round-off; beam3d 1.6e-5 (ill-conditioned, in target). Class B 11 (total 226).
- L119 (2026-12-06) C50-MULTIGROUP-SIDE1 (same owner request). 34 Pro probes (scratch c50): side 1 = originals iff the lowest-numbered sharing volume's group first appears at list position > 0, else duplicates. interface.cc pre-pass. Tests interface_convert_2d/3d_group_order1 (RED base). Differential 7 group-list inputs: only new tests. Class B 10 (total 225).
- L120 (2026-12-06) Owner: "si, adelante" (ELEMENT-INTPNT-DOF-ZERO-RECORD). Pro fills interface element_intpnt_dof (mean pair velocity, interface stress/strain in global axes), element_dof and average; no records for -empty elements. miscel.cc element_dof_interface_set, groundfl.cc group_type_only_empty. Tests element_intpnt_dof_interface2d1/3d1/empty1 (RED base). Differential 89 inputs: only these records. Pro quad6 interface third point 0 stress observed (not filed). Class B 9 (total 224).
- L121 (2026-12-06) Owner: "vamos con K14". Pro test/other hypo1/2/3/4/6/10 (scratch k14): von Wolffersdorff hyhis2 = Mohr angle of the midpoint stress of the last substep, hyhis3 = |M| with intergranular factors (GNU had re), hyhis6 = 1 - re, hyhis7 = |delta|/R clamped at 1 (also Niemunis visco). hypo.c sigma_ globals hypo_post_phimob/msize; hypoplas.cc writes them for the hyhis layout only. Delta projection onto R tried and rejected (hypo2 further from Pro; both converge as dt -> 0). Tests hypo_wolff_history_slots1/2/3, hypo_niemunis_history_slots1 (RED base). Differential 45 hypo inputs: only those slots. Class B 8 (total 223).
- L122 (2026-12-06) Owner: "C84". Pro probes (scratch c84): post_element_force includes contact springs (nodal force like spring2: coincident ones cancel, 0.2-long group alone 4/1/0, 3D 10 2 -1 -1 3) and interface elements (side presence, no force: 0.2-thick interface on the section gives 2/0.5 = half). bar2 in 2D and hex64 are invalid elements in both; Pro refuses single-node -contact_spring. calcul_force.cc. Tests post_element_force_2d_contact_spring1/2, _3d_contact_spring1, _2d_interface1/2 (RED base). Differential 56 inputs: only new tests. Class B 7 (total 222).
- L123 (2026-12-06) Owner: "haz lo que recomiendas con c117". Large-step visco exponential (scratch c117): old GNU substitution cycled (lambda 1.0156 / 0.0643, result = cap branch); Pro not converged (-0.973 .. -0.997 for caps 10 .. 20000). stress.cc: substitution while contracting inside the bracket, else Illinois; -0.8179868 for any cap. Limit tests needed the closed bracket (saturated exponent hits the root, g = 0). Tests large_step1/2; differential 29 visco inputs: only new tests. Class D row; B 6, D 97.
- L124 (2026-12-06) Owner: "por mi seguir al Pro, pero me preocupa lo que podemos romper por el camino" (C151). Pro return reads kapsh of the previous global iteration (prescribed-strain probes depend on the iteration count). First version read the nodal kapsh: kappa_shear_ip_state1 moved away from the Pro, fixed with the IP state (ELEMENT_INTPNT_DOF VERSION_NEW). Hardsoil: Pro iteration-independent, gamma_p excepted (lag oscillated). A/B 59 inputs: 28 change, 9 closer, none further; nonlocal GNU-only test retargeted. New B C157-HARDSOIL-RELAX (Pro oracle found by rebuilding node_dof by dof name).
- L125 (2026-12-06) Owner: "Vamos en el orden que las has puesto, salvo que alguna dependa de otras" (order STRESS-RECOVERY-INCREMENTAL, CONTACT-TARGET-REQUIRED, PROC-MAX, DOF-ELEMENT-DOF-SET, C157-HARDSOIL-RELAX, PRISM12-INTERFACE; no dependencies found). STRESS-RECOVERY-INCREMENTAL: A/B of the absolute recovery over the 727 materi_strain_total inputs (scratch sri), 29 change > 1e-6; Pro on them: mohrcou2 and update1 identical to the Pro, 4 closer, none further, the rest unchanged or rejected by the Pro. general.cc stress_recovery_absolute = 1; test stress_recovery_strain_total1 (RED base, GREEN new); materi_direct_wall retargeted (7.5 post point, node 5 sigyy 0). Suite 1711 OK.
- L126 (2026-12-06) Owner: "me parece bien. Clase C" (CONTACT-TARGET-REQUIRED). Row moved to class C (B 4, C 57, total 221); manuals contact_target_element_group, SEGUIMIENTO registry + Descarte, BACKLOG C40 note. No code change.
- L127 (2026-12-06) PROC-MAX skipped: depends on the F6 thread pool (multithread results differ, BACKLOG C92). DOF-ELEMENT-DOF-SET re-measured (scratch des2): Pro marks gvelx/gvely/saturation -no as the GNU; only void differs, and the Pro loses the start void in every input form (Gurson = von Mises, sigxx 1.15471 vs GNU 1.03826). Owner: "si, clase D". New D row VOID-START-LOST (B 3, D 98, total 221); test gurson_void_start1 pins the GNU; no code change.
- L128 (2026-12-06) Owner: "si, déjala abierta y sigue con PRISM12" (C157-HARDSOIL-RELAX). Measurements in BACKLOG C157 (b17cc18): the Pro reaches its end state in the first step; under strain-driven isochoric loading both programs depend non-monotonically on dt. Stays class B.
- L129 (2026-12-06) PRISM12-INTERFACE implemented (scratch p12). Pro probes: 7 points of the tria6 rule, jump interpolated with the tria6 N, frame t1 = (c0 - c5), element_intpnt_npoint 7 / method 0 / h = N/2: GNU = Pro to 1e-9 on two prescribed probes; solved two-prism15 model = Pro to 1e-6. Pro nodal element_dof contradicts the field (-8.74 vs 1): GNU least-squares tria6 fit, class D PRISM12-INTERFACE-NODAL (B 2, D 99, total 221). Tests interface_prism12_1/2, prism12_interface_error1 now pins the ground flow refusal.
