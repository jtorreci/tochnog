# group_interface

## Implementación

- **Elemento**: `interface_element()` in `interface.cc` (new file, added
  to the makefile as `interface.$(OBJ)`). Invoked from `elem()` in
  `elem.cc`, in the structural-elements branch, when
  `db_active_index( GROUP_INTERFACE, element_group )` is true.
- **Keywords** (data_class GROUP_TYPE) registered in `database.cc`:
  - `group_interface` (INTEGER, length 1, required GROUP_TYPE).
  - `group_interface_materi_elasti_stiffness` (DOUBLE, length 3, required
    GROUP_INTERFACE).
  - `group_interface_materi_memory` (INTEGER, length 1, required
    GROUP_INTERFACE).
- **New enums**: `GROUP_INTERFACE`, `GROUP_INTERFACE_MATERI_ELASTI_STIFFNESS`
  in `tochnog.h` / `tochnog-mod.h` (kept in sync), placed between
  `GROUP_INTEGRATION_POINTS` and `GROUP_MATERI_DAMAGE_MAZARS`.

## Modelo físico

- Interface strains = displacement differences between the two opposite
  sides (not gradients). In 2D the element is a quadrilateral with 4
  nodes; nodes {0,1} form side 1 and nodes {2,3} side 2.
- Elastic law:
  - `stress_normal = kn * strain_normal`
  - `stress_shear = kt * 2 * strain_shear`
  where strain = displacement difference / thickness (thickness absorbed
  in kn/kt, so thickness = 1).
- The displacement dof is `veli_indx` (velocity_integrated) or `dis_indx`
  (displacement), selected via `materi_velocity_integrated`.

## Ley constitutiva (Fase 3)

- **Sign convention (RF-5, rewritten 2026-10-19, C60)**: compression =
  `strain_normal` NEGATIVE, traction POSITIVE, for every node order.
  `interface_orient_normal()` (`interface.cc`) points the normal from
  side 1 towards side 2 using the geometry: the offset between the side
  centroids (thick interface) plus, per side, the centroid of the
  non-interface element that holds all the side nodes (`NODE_ELEMENT`;
  block 1 on the -n side, block 2 on the +n side). Without geometric
  evidence (free zero-thickness interface) the default normal is kept:
  2D `(-t_y, t_x)` with `t` from nodes 0 to 1, 3D the cross product of
  the side-1 edges. Gap (closed when strain `<= gap`), Mohr-Coulomb
  (`Fn = -kn*strain` positive under compression) and the expansion
  (`strain - alpha*T`) already used this convention; the tension cut-off
  now opens on a POSITIVE strain (it tested `< 0`). Verified against the
  Professional 02-08-2026: zero-thickness and thick quad4 interfaces
  between two blocks, four node orders each, normal -9.999999 and shear
  +/-2 everywhere (test-2026 `interface_orientation_node_order1`); free
  interface -1 / 0 / 0 / -1 for `1 2 3 4` / `3 4 1 2` / `2 1 4 3` /
  `4 3 2 1` (GNU before C87 -1 / +1 / +1 / -1: same orientation, the 0
  was the default gap, resolved by C87).
  The paragraphs below up to "Gap" describe the earlier rule.
- **Earlier rule (2026-08-14 to 2026-10-18)**: compression =
  `strain_normal` POSITIVE, traction NEGATIVE. This is the convention used by gap, tension_direct
  and `max_fric` (`kn*strain_normal` grows with compression). The old doc
  said "compression negative" — wrong, corrected 2026-08-14.
  NOTE (2026-09-03, verified against the Professional .dbs of
  mohr_coul_direct3): the orientation flip of the 2D normal (side-2 nodes
  numbered lower than side-1) makes the RECORDED accumulated strain
  NEGATIVE under compression (direct3 strain −1e-6, sigma_n −100 at
  t=1) — the internal sign of `strain_normal` depends on the element node
  numbering; the physical branch decisions (gap/tension/max_fric) only
  compare magnitudes/signs consistently within one element. The yield
  limit uses `max_fric = |c - kn*strain_normal*tan(phi)|` so that the
  normal FORCE is positive under compression regardless of the numbering.
- **Gap** (`group_interface_gap`, CONVERGENCE 2026-09-04): the
  interface is CLOSED when the accumulated normal strain `<= gap` and
  OPEN when `strain_normal > gap + INTERFACE_OPEN_TOLERANCE` (1e-12,
  `interface.cc`, added to `gap` after it is read; C140 2026-12-03:
  Professional pure shear probes closed at 9.2e-13 / 7.9e-13 and open at
  1.0e-12 / 1.2e-12 for element sizes 1 and 10; tests
  `interface_shear_closed1`, `interface_open_tolerance1/2`) (manual Professional 6.625: "Only
  when the sides displacements are such that the normal strain becomes
  lower then the specified gap value the interface will be closed and
  start to generate stresses"). An opened interface "does not have
  stresses" (6.628): the stress record/rhs are exactly 0 and only the
  residual stiffness (`group_interface_materi_residual_stiffness`,
  default 0.01) stays in the matrix for regularization. A physical gap
  is a NEGATIVE gap value; the default without the record is 0 (F4 T6f
  C87, 2026-10-21; `gap = 0.` in `interface_element()`, before that
  +1e20, always closed — the manual: "if you want to allow always
  tension stresses set gap to, by example, 1.e20"). While open (gap or
  tension limit) the per-IP block skips the Mohr-Coulomb return (no
  friction, no dilatancy), zeroes the tangential force (record, rhs and
  `ELEMENT_INTERFACE_FORCE_TANG` history, so it rebuilds from the
  re-closure) and puts `kt * residual_factor` in the matrix, the same
  regularization as the normal direction. The accumulated strain is stored in
  `ELEMENT_INTERFACE_STRAIN_NORMAL`. NOTE (2026-09-04): the pre-fix code
  inverted the condition (open when `strain <= gap`) with a −1e20
  default — correct for tests without a gap record, but it left
  interfaces with an explicit positive gap (patch1: 1.e20) ALWAYS open
  and the closed phase of a physical gap carried only the residual
  stress.
- **Closed-phase stress accumulation** (`ELEMENT_INTERFACE_FORCE_NORM`,
  new internal history per integration point, registered in
  `database.cc`, allocated in `top.cc` for every interface group):
  `stress,normal` is NOT `kn * strain,normal_total`; it is kn times the
  normal strain of the steps that END CLOSED (the free travel of an
  open gap never builds stress). Per step and per IP:
  `force_norm += kn * (delta_mechanical_strain - thermal_increment)`
  when the step ends closed, `force_norm = 0` when it ends open (an
  opened interface does not have stresses; a later re-closure rebuilds
  the stress from the penetration of the closing step). Verified
  step-by-step against the Professional per-step prints of `interface2`
  (gap 0.1, 200 steps of −1e-3: open with stress 0 during the free
  travel, stress −1 at the closing step 100 and −101 = kn·(−101·1e-3)
  at step 200 — NOT kn·(−0.2)). Without a gap record the interface is
  always closed and `force_norm` equals `kn*strain,normal` (all the
  non-gap corpus tests are bit-identical up to FP round-off).
- **Tension limit** (`group_interface_materi_plasti_tension_direct`): the
  interface opens in TRACTION when the accumulated TOTAL normal force
  `|Fn_total| = |kn*strain_normal| > tension_limit` (requires
  `strain_normal < 0`) and only if it was still closed. On opening the
  state becomes OPEN (stress 0, residual stiffness), the same handling
  as the gap-open state.
- **Residual stiffness** (`group_interface_materi_residual_stiffness`):
  fraction of the original stiffness used as matrix regularization when
  the interface is open (default 0.01; no corpus test sets it).
- **Cumulative Mohr-Coulomb** (`group_interface_materi_plasti_mohr_coul_direct
  phi c phi_flow`, manual Professional 6.632 — angles in RADIANS): active
  by the PRESENCE of the record (D2). With phi=0,c=0 the limit is 0 →
  free sliding; without the record the interface stays purely elastic
  (Fase 1). The limit applies to the TOTAL tangential force, stored in
  the history `ELEMENT_INTERFACE_FORCE_TANG` (spring.cc pattern, GET
  VERSION_NORMAL with GET_IF_EXISTS, PUT VERSION_NEW):
  - `trial = f_t_old + kt1*du_tang` — the stored history `f_t_old` is
    the CLAMPED force of the previous step (F4 T6d C52, 2026-10-11; see
    the convergence record below). From 2026-08-30 to 2026-10-11 it was
    the ELASTIC trial `kt*gamma_total`, which has no memory of the
    plastic slip (a reversal did not unload)
  - `max_fric = |c + Fn*tan(phi)|` with `Fn = -kn*strain_normal`
    (POSITIVE under compression — verified against the Professional
    plateau of mohr_coul_direct4: c + |Fn|*tan(phi) = 1.20271 with
    c=1, phi=0.2, sigma_n = -1; the manual text "Fn negative under
    compression" is a sign slip of the manual)
  - clamp: `f_t = clamp(trial, ±max_fric)`; if plastified →
    `stiff_tang = 0` (consistent tangent, D3, avoids Newton oscillation
    at the elastic/plastic boundary)
  - CONVERGENCE (2026-09-03): the assembled rhs carries the FULL
    accumulated forces (spring.cc pattern), NOT the step increment:
    `stress_normal = kn*strain_normal_acc` and `stress_shear = f_t`
    (elastic: `kt*gamma_total`). With an incremental rhs the node
    reactions of a multi-step run only showed the last increment
    (mohr_coul_direct3: −50 vs the Professional −100 per node =
    w*kn*eps_acc) and a constant load made the interface creep one
    increment per step (interface9: 10 equal steps vs the Professional
    single-step static equilibrium).
- **phi_flow = dilatancy (RF-4, non-associated flow)**: if plastified and
  `phi_flow > 0`, the INCREMENTAL plastic slip of the step opens the
  interface in both sliding directions:
  `strain_normal += -dgamma_inc * tan(phi_flow)` where `dgamma_inc =
  dgamma` (the trial starts from the clamped force, so the return
  multiplier is already the plastic slip of THIS step; the elastic-trial
  history needed `dgamma - gamma_pl_old` — mohr_coul_direct3
  sigma_n = −200 = kn*(−1e-6 − 1e-6*tan(pi/4)), not −250). Feeds back
  into the normal history → gap/tension/max_fric of the next step.
- **Memory model** (`group_interface_materi_memory`): `-updated_linear`
  (default) computes the interface normal/tangent from `coord` (current
  configuration) each step; `-total_linear` reads the time-0 reference
  geometry (`NODE_START_REFINED` of side-1 nodes) so the interface keeps
  its original orientation even when the mesh deforms. Invalid values
  raise `db_error` (pattern `conspr.cc`). Read in `interface_element()`
  before the geometry block.

## Validación

- **Fase 1 elástica**: test 2 bloques (`/tmp/iface2.dat`) — kn=100→0.044,
  kn=1000→0.0018, kn=1e6→-0.003 (aprox soldado), kn=0.001→≈1.0 libre,
  sin interfaz→-0.0066. Límites físicos correctos.
- **Fase 3 validada (familia `iface_mc`, 13º test de build_safe.sh, 10 runs)**:
  - (a/a') fricción alta sostiene: phi=45°, c=0, Fy=5 < límite ≈ 80 →
    vely(nodo 6) ≈ 0 (0.20 en 10 pasos / 0.006 en 1 paso — invarianza de
    nº de pasos OK, mismos targets).
  - (b/b') fricción nula desliza: phi=0, c=0 con record PRESENTE → límite 0
    → `element_interface_force_tang`(2) = 0 (deslizamiento libre; fallback
    cinemático: vely=5 prescrita en los nodos 5-8).
  - (c) tracción abre: tension_limit=1.0, Fx=+10 → velix(nodo 6) = +3.88
    (strain_normal < 0; el código viejo exigía compresión y nunca abría).
  - (d) gap cierra con compresión: gap=0.001, Fx=-10 → strain 0.138 > gap →
    velix(nodo 6) ≈ 0 (−0.06; el código viejo abría bajo compresión).
  - (memory) `-total_linear` explícito: mismos targets que (a)
    (`iface_mc_mem`).
  - (dil/dil_1step) dilatancia RF-4: phi_flow=30° → strain_normal acumulado
    NEGATIVO (−2.8065 en 10 pasos / −2.82675 en 1 paso) frente a +0.0802
    con phi_flow=0 — la apertura por deslizamiento plástico supera la
    compresión. Diferencia 1-paso vs 10-pasos ~0.7% (dilatancia depende del
    |du_tang| incremental).
  - (num) clamp del MC numérico: c=50, phi=0, vely=1000 prescrita →
    `element_interface_force_tang`(2) = 50.0 exacto en todos los pasos
    (= max_fric = c; sin MC sería elástico ~2e5).
  - Discriminadores vs el código viejo: (b)/(b') elástico puro →
    force_tang ~10⁴ ≫ 1.0 FALLA; (c) nunca abre → velix −13.66 FALLA;
    (d) abre con compresión → velix grande FALLA.

## Ensamblaje

- The stiffness matrix is `[K -K; -K K]` on the displacement dofs of the
  two sides, with K = kn (normal) + kt*2 (tangential) projected onto the
  interface normal/tangent.
- Follows the `spring.cc` pattern: assembly on `vel_indx` (velocity dof).
  The nodal force is `-sign*stress*dir` (principle of virtual work), the
  matrix/lhside from `K*dtime`.
- **Sign convention (2026-08-13)**: the nodal force must be
  `-sign*(stress*dir)`; with the opposite sign the interface pushes
  instead of resisting (kn high increased the displacement).

## Validación

- Test 2 bloques (`/tmp/iface2.dat`): un bloque izquierdo fijo y un
  bloque derecho empujado, conectados por la interfaz. Verificado:
  - kn=100 → velix(nodo6)=0.044
  - kn=1000 → 0.0018
  - kn=1e6 → -0.0032
  - kn=0.001 → ≈1.0 (deslizamiento libre)
  - Sin interfaz (bloques soldados) → -0.0066
  El límite kn→∞ tiende al modelo soldado, kn→0 al deslizamiento libre —
  comportamiento físico correcto.
- La fuerza usa la velocidad relativa entre lados `(v_side2-v_side1)*dtime`
  (incremento de desplazamiento), no `dis_indx` (que es -1 con
  velocity_integrated).

## Pendiente / validación

- El test aislado (1 elemento de interfaz con lados prescritos) no valida
  bien porque los dofs prescritos no dejan que la interfaz frene.
- `control_mesh_convert` (bar2 -> quad4) implementado en la Fase 2 (commit
  `490545b`); el quad4 de interfaz también puede definirse manualmente.
- Solo 2D; el caso 3D (normal en z, 2 tangentes) está esbozado pero no
  validado.

## Detalles

- `normal`/`tangent` se calculan de la geometría: tangent a lo largo del
  lado 1, normal perpendicular (2D).
- La deformación usa el incremento `du_new - du_old` (acumulativo).

## Bugfix 2026-08-24: ddum3 sin inicializar en interface_element (NaN con -O1)

`db(GROUP_INTERFACE_MATERI_ELASTI_STIFFNESS, ..., ddum3, ..., GET_IF_EXISTS)`
no escribe `ddum3` cuando el record no existe, y el buffer local estaba sin
inicializar: en modelos que solo usan `group_interface_groundflow_*` (sin
rigidez elástica) `kn/kt1/kt2` quedaban con basura de stack. Compilado con
gcc 14.2 -O1 la basura contenía no-finitos y la matriz ensamblada daba NaN
(BI-CG "initial error -nan", test groundflow_interface). Con -O0 o con el
gcc del entorno anterior la basura no mordía — UB latente desde 2026-08-20.

Fix: `array_set(ddum3, 0., 3)` antes de la lectura. Regla general para todo
el codebase: inicializar SIEMPRE los buffers pasados a GET_IF_EXISTS.

## Sprint 8 additions (2026-08-24)

Three keywords completing the family (manual Professional 6.625/6.630/6.636):

- `group_interface_condif_conductivity`: q = k*(T1-T2) on the temp dofs
  of the facing node pairs with symmetric tangent — mirrors
  `group_interface_groundflow_permeability` exactly (interface.cc, right
  after the groundflow block; guarded by `condif_temperature`).
- `group_interface_materi_expansion_normal`: eps_th_total =
  alpha*T_avg (sides averaged) subtracted from the accumulated strain
  for the gap/tension/Mohr-Coulomb state (`strain_eff`); the INCREMENT
  d(alpha*T) is subtracted from du_norm so the normal FORCE this step
  is stiff*(du_norm - d_eps_th) — the same incremental eigenstrain
  pattern as stress.cc thermal strains. The stored
  ELEMENT_INTERFACE_STRAIN_NORMAL history stays purely mechanical (no
  thermal re-counting). Empirical: force per node pair = kn*alpha*T
  (test shows 2*kn*alpha*T sigxx for the 2-pair quad4).
- `group_interface_tangential_reference_point` (3D): t1 = perpendicular
  part of (ref - element centroid), t2 = n x t1; falls back to the
  default frame when the perpendicular part degenerates. Memory-model
  consistent (centroid from NODE_START_REFINED with -total_linear).

Also fixed the checklist: `group_interface_ground` never existed
(artifact); `_materi_memory` was already done (643865b);
`_elasti_sti`/`_residual_sti` are OCR truncations of `_stiffness`.

GOTCHA (bit me): ANY enum insertion in tochnog.h requires a FULL CLEAN
BUILD — incremental .o mixing old/new enum numbering corrupts the binary
with phantom check errors ("at least one of materi_velocity_integrated
or materi_displacement..." from mismatched ids). This is the documented
AGENTS.md build rule; now verified the hard way.

## Convergence record 2026-09-03 — interface Mohr-Coulomb direct (mohr_coul_direct3/4)

Changes in `interface_element()` (interface.cc) + `data()` (data.cc),
verified against the Professional binary .dbs (user-supplied 25-10-2023):

1. **Full-force assembly** (interface.cc, constitutive block + assembly):
   the element rhs now carries `stress_normal_ip = stiff*strain_normal_ip`
   (accumulated incl. this step + dilatancy) and the clamped accumulated
   trial `f_t` for the shear (both MC and elastic: `kt*gamma_total`).
   The records use the same accumulated values (rec_stress block
   unchanged, reads the same per-IP arrays). The matrix/tangent and the
   Lobatto-weighted per-pair assembly are unchanged.
2. **Incremental dilatancy**: `dgamma_inc = dgamma - gamma_pl_old` with
   `gamma_pl_old = (|f_el_old| - min(|f_el_old|, max_fric))/kt1`
   (superseded 2026-10-11, F4 T6d C52: with the clamped history
   `dgamma_inc = dgamma`).
3. **Fn sign**: `max_fric_abs = |c - kn*strain_eff*tan(phi)|` (the
   accumulated strain is negative under compression, so this equals
   |c + |Fn|*tan(phi)|).
4. **`control_reset_dof -sigxx/-sigyy/-sigzz` → interface pre-stress**
   (data.cc, inside the CONTROL_RESET_VALUE_CONSTANT branch): after the
   node-dof reset, interface elements whose normal aligns with the reset
   axis (dot > 0.99 over the reference geometry) get
   `ELEMENT_INTERFACE_STRAIN_NORMAL := reset_value/kn` (all IPs, both
   versions). Verified: direct4 reset −sigyy −1 → the .dbs probe shows
   `element_interface_strain_normal 3 -1e-06 -1e-06` == the Professional
   epsilon_n = −1e-6.
5. **`control_reset_interface`/`_interface_strain` FIX** (data.cc): the
   reset block was nested inside `if (max_reset>=0)` (the control_reset_dof
   gate) AND bounded by `db_max_index(CONTROL_RESET_INTERFACE...)` which
   returns −1 although the records are active (measured: record 15 active,
   max index −1) AND wrote one value with a leftover length (only
   VERSION_NORMAL). Now: unconditional scan of the control range with
   `db_active_index` (0..1000), fires at its own control index, zeroes ALL
   ns1 slots of ELEMENT_INTERFACE_STRAIN_NORMAL / FORCE_TANG(_2) in BOTH
   versions. Without this fix interface7 (2 one-step phases separated by a
   reset at index 15) accumulates −2 instead of −1 with the new
   accumulated records.

Blast radius (corpus 363): 141 PASS (baseline 140) / 200 RUNFAIL /
22 PARSE; interface1/7/8/9/12/14/15/patch + conspr1-7 rc=0; direct3 rc=0
(σn −199.99997, node_rhside ±99.99998 — identical to the Professional).
mohr_coul_direct4 = RUNFAIL blocker: GNU 0.251052 vs target 0.10244 at
t=100. The GNU reaches the static plastic equilibrium (u3 = cap/4 = 0.25
with cap ≈ c = 1.0 since the kinematic σn relaxes to ~0 as the blocks
drift) while the Professional's σn = −1 (the −sigyy reset) is held for
the whole 100 s run (its stress-dof state persists; u3 relaxes to
0.10244). Reproducing it requires the reset to act as a PERSISTENT
pre-stress on the block + interface stress-dof mechanics, not just an
initial condition — out of scope of the interface family.

## Convergence record 2026-09-04 — gap multi-step, reset semantics, thermal (interface2/10/expans3)

Changes in `interface_element()` (interface.cc), `data()` (data.cc,
resets), `print_interface_stress.cc` and the new history
`ELEMENT_INTERFACE_FORCE_NORM` (tochnog.h/tochnog-mod.h enum sync,
database.cc registration with the FORCE_TANG pattern: DOUBLE, length 4,
fixed_length 0, version_all 1, print_only 1, class/required ELEMENT;
top.cc db_allocate VERSION_NEW under `any_interface`). Verified against
the Professional per-step prints and `.dbs` (25-10-2023):

1. **Gap condition inverted** (interface.cc): closed when the
   accumulated normal strain `<= gap`, open when `> gap` (manual 6.625);
   default gap +1e20. Pre-fix code opened when `strain <= gap` with a
   −1e20 default (correct only for tests without a gap record). patch1
   (gap 1.e20) was stuck ALWAYS OPEN → now closed.
2. **Closed-phase stress history** `ELEMENT_INTERFACE_FORCE_NORM`: per
   IP, per step: closed → `+= kn*(delta_n - thermal_inc_step)` (delta_n
   measured against the pre-step stored strain, so the dilatancy opening
   of the MC block is included); open → `= 0`. `stress,normal_ip` (record
   + rhs) = this history. Equals `kn*strain,normal` for the always-closed
   tests (bit-identical up to FP round-off) and reproduces the
   Professional `interface2` trajectory exactly (−1 at the closing step
   100, −101 at 200).
3. **`control_reset_interface_strain` semantics** (data.cc): per manual
   6.355 it zeroes the accumulated STRAINS but REMEMBERS the stresses.
   The stress lives in `ELEMENT_INTERFACE_FORCE_NORM`, so the strain
   reset now zeroes `ELEMENT_INTERFACE_STRAIN_NORMAL` only and leaves
   FORCE_NORM untouched (pre-fix the code zeroed the strain history and
   the next step re-compressed the interface — interface10: displacement
   −6e-4 → −1.2e-3, strain −6e-4 instead of 0). `control_reset_interface`
   (full) additionally zeroes FORCE_NORM + FORCE_TANG(_2). The
   `control_reset_dof -sigxx/-sigyy/-sigzz` pre-stress additionally sets
   FORCE_NORM := the reset stress value.
4. **Thermal expansion along the normal + into the stress**
   (interface.cc): the thermal pseudo-load subtracts the increment along
   the interface NORMAL (`du_ip -= alpha*dT*n_hat`, pre-fix: x component
   only → spurious tangential slip −alpha*dT/sqrt(2) on a 45-degree
   interface); the closed-phase stress accumulates `kn*(delta_n −
   alpha*dT)` so a heated constrained interface carries
   `kn*(-alpha*T)` (expans3: sigma_n = −1 = 1*(−1)). The strain history
   stays purely mechanical; `strain_eff = n − alpha*T_total` keeps
   driving the gap/tension/MC state.
5. **Tension status record** (interface.cc output block): CLOSED when
   `strain_eff <= gap`, OPENED otherwise (was inverted).

Blast radius (corpus 363): 150 → 153 PASS (interface2, interface10,
expans3 rc=0; interface13 stays RUNFAIL as a corpus-test bug, see the
user manual — both codes compute 0.67082 while the target demands
1.11803 = |du|/2 and the Professional itself reports "Error detected");
interface1/7/8/9/12/14/15/patch + conspr1-7 rc=0 unchanged.
`patch1` = RUNFAIL blocker sharpened: gap fixed (sigxx 1199.49 →
1200.01, the interface transmits again) but its ±1e-3 ABSOLUTE targets
on a kn=1e11 penalty system need direct-solver precision: the default
Bi-CG leaves ~1e-6 relative solution error, which kn=1e11 amplifies to
hundreds of kPa in sigma_n (GNU 1431 per-intpnt vs Pro 960 uniform),
and the SuperLU sparse path segfaults on this model (so_suplu.c) —
pending solver work, same root as interface_bar2_hex8.
`interface11` = mesh_interface_triangle_* family (manual 6.854/6.855/
6.201): generating interface elements by intersecting a triangulated
plane with a tet4 mesh — not registered, real mesh-generation feature
(out of sprint scope, documented).

## Convergence record 2026-09-04 — the interface element measure (patch1)

The assembled per-pair spring force and stiffness must carry the element
MEASURE: `force = w_i * L * sigma` and `stiffness = w_i * L * kn` with
L = the element length (2D line) or the face area (3D surface). The
historical assembly used the bare Lobatto/even weights (sum 1 = the
UNIT-measure element), which is exact only for the unit-length interfaces
(interface1: length 1) and silently under-integrates every other element.

patch1 of the corpus (two inclined quad6 interfaces of length 1.677/0.559
between loaded quad9 blocks) converged to sigma_n = 1610/1073/536 per
intpnt (mean 1431) instead of the Professional's uniform 960: without the
length the discrete force system loses the load-path moment arm (the
length-weighted centroid of the pairs = the load line only WITH the
measure) and the uniform traction cannot balance the applied edge load.
The fix (2026-09-04): `iface_measure` in `interface_element()` — the 2D
chord between the first and the last side-1 node (reference geometry per
the memory branch: -total_linear → NODE_START_REFINED), the 3D face area
by the triangle fan (the tochnog hex8/quad4 face numbering is a bowtie
order — the crossed-diagonals formula gives 0). With the measure the
per-IP sigma_n = 960.0000000 with the direct solver (rc=0); the
unit-length validations are unchanged (rc=0).

PENDING (same lote): the mpc_linear_quadratic tying (mpc3/4: 0.299/0.350
vs 1/3 — the generated ties constrain the velocity dofs but the mixed
σ-dofs of the tied nodes stay free → non-homogeneous field), the
phreatic-multiple + mechanics coupling (ground8), the materi_dynamic
explicit limit (dynamic1/2/5/8).

## Convergence record 2026-09-07 — prism6 volume integration 24x bug (interface11)

interface11 of the corpus (3 tets cut by a triangulated plane, generated
zero-thickness prism6/hex8 interfaces, target el4 σ = −1) was blocked by
a PRE-EXISTING bug of the `-prism6` VOLUME integration in polynom.cc
(the interface element itself was consistent; the wedge neighbour was
not). Minimal model: two stacked wedges + zero-thickness prism6
interface gave GNU σ_iface = −24 (asymptotic) vs Pro −1.0; with hex8
neighbours the same setup was exact.

Mechanism (measured): the PRISM6 branch of pol() used 6 integration
weights of 0.25 (sum 1.5) and its volume[] fell through to the hex8
branch `weight*8*detj` — but the wedge reference cell (standard triangle
area 1/2 × zeta∈[0,1]) has volume 1/2, so every volume integral came out
`8*1.5/0.5 = 24x` the physical one. The stiffness, mass, gravity loads
and the nodal forces on the triangular faces scaled by 24: a single
wedge with the exact field u=−z, E=1, σ=−1 gave nodal reactions ±4
instead of the consistent ±A/3 = ±1/6 (measured pr1.dat). The
zero-thickness interface (whose per-pair force w_i·A·kn·du is the
physical consistent one) then had to carry σ 24x larger to balance the
wedge → σ_iface = −24. The old z-levels (0.5 and 0.75, both in the upper
half) additionally mis-integrate OBLIQUE wedges (the interface11 cut
pieces connect the z=0.6 face to the z=1 face; their Jacobian varies
along zeta), which bent the field away from u=−z (cut-plane node_dof
−0.626..−0.758 instead of −0.6, per-pair σ_iface −0.32..−0.88).

Fix (polynom.cc, PRISM6 branch + volume[]): rewrite the rule as the
degree-2 triangle rule (weights 1/6, sum 1/2) × 2-point Gauss in zeta
(weights 1/2) → 6 points of weight 1/12 (sum 1/2 = the reference
volume), volume = weight*detj (PRISM15 pattern). This is the layout the
Professional integrates (its wedge element_intpnt_coord shows zeta =
0.2113/0.7887 = 1/2 ± 1/(2√3)). Results: minimal model σ_iface =
−1.00000008 with reactions ±0.1666664 (Pro −1.0, ±1/6); interface11 el4
= −1.00000008, el5 = −1.00000286, el6 = −1.00000748, cut-plane node_dof
−0.6000014 (u=−z within solver tolerance), rc=0 (was −13.74). The wedge
element itself is now exact on the constant-stress patch test (faces
carry the consistent load) for straight and oblique prisms alike.

Blast radius (family, rc=0 kept): interface1/2/3/7/8/9/10/11/12/14/15,
interface_patch, interface_bar2_quad4, interface_bar3_quad8,
interface_quad4_hex8(_many), interface_quad8_hex20,
interface_tria3_prism6, conspr1-7, patch1, mohr_coul_direct3, expans3,
elasti6.

## Conversión tria3→prism6 / quad4→hex8: bug latente del reparto y del
## signo (CLOSED 2026-09-07, sprint interface_tria3_prism6)

The converted-interface family (control_mesh_convert: bar2→quad4,
bar3→quad6, tria3→prism6, quad4→hex8, quad8→hex18) carried TWO coupled
defects that only the interface STRESS records expose (the corpus
targets are bulk post_point stresses, so every test passed rc=0 while
reporting compression as POSITIVE):

- **Sign inversion (whole 3D converted family)**: interface_convert()
  created the side-2 copies SHIFTED 0.01 along the element normal. The
  copies therefore sat beyond side 1 along +n, and interface_element()
  oriented the 3D normal with the geometric flip `dir = n.(cm1-cm2)`:
  dir < 0 → the normal was flipped to point from side 2 to side 1 →
  compression (du = u(side2)-u(side1) < 0) reported POSITIVE stress.
  Measured on the Professional 25-10-2023 .dbs the copies are
  COINCIDENT (zero-thickness), so dir = 0, no flip, and the record
  normal = cross(side-1 face) points from the side-1 block to the
  side-2 block → compression NEGATIVE. GNU measured before the fix:
  interface_tria3_prism6 +1.51, interface_quad4_hex8 +1.005,
  interface_quad4_hex8_many +1.005, interface_bar2_hex8 +1.005,
  interface_quad8_hex20 +1.005 vs Pro −1.0 everywhere (the 2D family was
  not inverted: its orientation is the numbering heuristic, independent
  of the shift).
- **1/6-1/3-1/3-1/6 reparto (tria3→prism6)**: each tria3 of a
  triangulated quad was converted independently, creating a FRESH
  duplicate set per element and reconnecting the +normal-side neighbours
  per element. The two triangles of the shared quad have OPPOSITE
  windings (GiD/hex8-face order: e3 = (5,6,7) CCW+, e4 = (6,7,8) CW), so
  e4's raw normal points the other way: the diagonal nodes 6,7 got a
  second duplicate on the wrong block and their ORIGINALS ended attached
  to nothing but the interface elements. The discrete system cannot
  transfer the consistent quad nodal load 1/4 per node: it converges to
  a ~uniform per-IP σ (+1.51) whose nodal split is 1/6-1/3-1/3-1/6
  (per triangle 1/3 to its own nodes). The Professional mesh splits the
  four face nodes ONCE (bottom block = originals 5,6,7 + copy of 8, top
  block = copies 19,20,21 + original 8) and its discrete system
  rebalances to per-node 1/4 through the emergent per-IP pattern
  −1.5/−0.75/−0.75 (corner pairs carry k = kn/6, diagonal pairs
  k = kn/3 → du_corner = 2·du_diag → equal nodal forces).

Fix (interface.cc, interface_convert()): (a) side-2 copies are created
COINCIDENT (zero-thickness, shift = 0 — matches every Professional .dbs
of the family); (b) per-corner pair bookkeeping: every interface node is
duplicated EXACTLY ONCE; the original stays with the block on the
-normal side of the FIRST interface element (lowest number) that
contains the corner, the duplicate goes to the +normal side (per-node
reconnection by the centroid test — other interface elements are never
reconnected); (c) the element-record side 1 = the block of the
LOWEST-numbered volume element sharing the whole face (verified on Pro
variants with swapped element numbers), so the record slots are
(side-1-block node, side-2-block node) per corner in input order;
(d) the side-1 face is ordered counter-clockwise around the normal that
points from the side-1 block to the side-2 block (transposition of slots
0 and 1 when the cross product points the other way; interface_element()
derives the zero-thickness normal as cross(side-1 first three nodes)).
A pre-pass classifies the side-1 sign per element BEFORE any node is
duplicated (a lazy scan mid-conversion would miss the already-reconnected
volumes).

Results vs Professional 25-10-2023 (interface stress average): tria3_prism6
e3/e4 −1.00000008/−1.00000008 (Pro −0.99999936/−0.99999988), per-IP
−1.5/−0.75/−0.75 and −0.75/−0.75/−1.5 IDENTICAL to the Pro layout, nodal
forces exactly 1/4 per node; quad4_hex8 −1.00000036 (Pro −1.0);
quad4_hex8_many −1.00000008..−1.00000036 with element records
BYTE-IDENTICAL to the Pro (10-13); bar2_quad4 −1.00000008 (Pro
−1.00000095); bar3_quad8 −0.99999934 (Pro −0.99999936); quad8_hex20
−1.00000206 (Pro −1.00000085). rc=0 in all 29 family tests, corpus
200 PASS / 150 RUNFAIL / 5 SEGV / 8 PARSE (no regressions), build_safe
suite 16/16. interface13 stays the documented corpus bug (its own
record semantics 0.67082 vs the target 1.11803 = |du|/2 — pre-existing
and identical on both codes).

## 2026-10-10: buffered node copies in interface_convert() (F4 T9)

`interface.cc` `interface_convert()` copied `NODE_DOF` and
`NODE_DOF_START_REFINED` of a side-1 node into its new side-2 copy (and
into the new quad8 face-centre node of the hex20 conversion) by passing
the `db_dbl()` pointer of the source record straight to the `db(... PUT)`
of the new node. A PUT beyond the allocated range of the item reallocates
its data array, so the copy read freed memory (heap-use-after-free; ASan
on the Professional `interface_bar2_hex8`, `interface_bar3_quad8`,
`interface_quad8_hex20`). The three copy sites now go through
`interface_copy_node_dbl()` (local buffer, then PUT), the same fix as
`mesh_copy_node_item()` in `mesh.cc` (`fd477ff`). Results unchanged
(build_safe 171 OK, every suite `.dbs` identical).

ASan after the fix: the three inputs pass `interface_convert()` cleanly;
the first ASan report is now a separate defect in `interface_element()`
(~line 1031): `element_interface_intpnt_materi_tension_status` is an
INTEGER record, but it is written from a `double` buffer allocated with
`get_new<long int>()` (released with `free()`) and the PUT passes `idum[1]` as
the integer array with length `n_intpnt` (stack-buffer-overflow read).
The tension status values written to the database are therefore
garbage. Not fixed in F4 T9 (it changes that output): BACKLOG C48.

## 2026-10-10: tension status written as integers (F4 T10, C48)

`interface.cc` `interface_element()`, output-records block: the status
array is now a `long int` buffer (`get_new<long int>(n_intpnt)`), filled with
`-CLOSED` / `-OPENED` (negative enum, so the printer writes `-closed` /
`-opened` like the Professional) and PUT as the integer array
(`db(..., rec_status, ddum, n_intpnt, ..., PUT)`) for VERSION_NORMAL and
VERSION_NEW. The five output buffers come from `get_new<double>` /
`get_new<long int>` (`new[]`) and are now released with `delete[]` instead of
`free()`.

Nothing reads the record back: `database.cc` marks it `print_only`, the
only other reference is the length/allocation set-up in `top.cc`
(`db_data_length_put`, `db_allocate`). Other outputs and results are
therefore unchanged (corpus A/B: only this record changes).

Verification: Professional 02-08-2026 sweep over the 20 `interface*`
inputs of its `test/other` corpus: every record the Professional writes is
`-closed`; the GNU now prints the same line for the same element in all
of them except `interface_bar2_hex8`, where the element numbering after
`control_mesh_extrude` + `control_mesh_convert` differs (pre-existing,
BACKLOG C50). The `-opened` value was checked on the dedicated input
`interface_tension_status1` (Professional: `-closed` x3 / `-opened` x3).
Two GNU runs now give byte-identical `.dbs` files (apart from
`time_calculation`). Test: `validation-suite/test-2026/
interface_tension_status1.dat` in `build_safe.sh` (status lines + two-run
`.dbs` identity; old GNU printed `2 -total_linear 3`).

## Convergence record 2026-10-11 — Mohr-Coulomb history = clamped force (F4 T6d C52)

- **Symptom**: with the inertia gate of the post-solve material pass
  removed (C52), test-2014 `iface_gen`, `iface_gen_geom`,
  `iface_gen_method` diverged (node 6 disy −0.1009 → −7.417). Root cause
  in `interface_element()`: the tangential history
  `ELEMENT_INTERFACE_FORCE_TANG` (`_TANG2` in 3D) stored the ELASTIC
  trial `kt*gamma_total`, so the friction force was `clamp(kt*gamma_total)`:
  no memory of the plastic slip, no elastic unloading after a slip
  reversal. The one-iteration lag of the material state (C35) masked it.
- **Professional oracle**: quasi-static slip-reversal probe (slide at
  `c = 5`, reverse by 5 increments of −0.2): Professional 02-08-2026
  shear 4.000000083, analytic 4.0, GNU before 5.0, GNU after 4.0.
  `control_reset_interface_strain` (manual 6.355, stresses remembered)
  in the middle of the same probe: Professional 4.000000083, GNU after
  4.0 (before 5.0); `control_reset_interface` (everything to 0):
  Professional and GNU −1.0 (before and after).
- **Fix** (`interface.cc`): the history PUT is the clamped force
  `f_t_ip` / `f_t2_ip`; the trial is `f_t_old + kt*du_tang`; the
  dilatancy increment is `dgamma` (the `gamma_pl_old` correction and the
  `f_t_el_ip` / `f_t2_el_ip` arrays, never freed, were removed). No
  change in `data.cc`: the strain reset keeps `FORCE_TANG` (now the
  remembered stress, manual 6.355) and the full reset zeroes it.
- **Unchanged** (investigation on 55 inputs): every Professional
  `interface*`, `mohr_coul_direct1-8`, `tension_direct1`, `taylor3`;
  `interface_patch` keeps its target −10 (the old note that an
  incremental trial stalls at −5.55 is not reproduced with the
  post-solve material pass).
- **Targets**: test-2014 `iface_mc_slip`, `iface_mc_slip_1step`,
  `iface_mc_num` restored to their original 2014 targets 0 / 0 / 50
  (the physical clamped force; [CORPUS-STALE-TARGETS](../archive/CORPUS-STALE-TARGETS.md) §1) plus a target on
  `element_interface_intpnt_stress 2 1` (same values). New test-2026
  `interface_mc_slip_reversal1` (RED 5.0, GREEN 4.0).
- **Resolved 2026-10-19 (C60, owner decision: adopt the Professional
  rule)**: see "Sign convention (RF-5)" above. The test-2014 targets
  written with the old orientation (thick interfaces, compression
  positive) were corrected: `iface_mc_gap` (a compressed interface with
  gap 0.001 opened and the block flew to -190; now closed, normal -10 =
  force 10 / length 1), `iface_mc_dil` / `_1step` (confined dilatancy now
  adds compression: -1.49338, was -1.39338, a tension), `iface_expansion`
  (the heated interface now compresses the blocks against the walls:
  sigxx -0.998004, was +0.998004), `iface_tangref` (tang2 -4.9998: the
  frame `t2 = n x t1` follows the new normal).
- **Former open difference found by the same probe (BACKLOG C60)**: the normal
  component of `element_interface_intpnt_stress` follows the internal
  orientation (node order) of the element (+10 / +10 / -10 for the node
  orders `2 4 9 10` / `9 10 2 4` / `4 2 10 9`), while the Professional
  writes -10 (compression negative) for all three. Re-scoped 2026-10-17
  (F4 T6f LOW queue Q2, probes `scratchpad/lowq/c60/`): with
  `_plasti_mohr_coul_direct` + `_tension_direct` the orders whose
  numbering rule (`interface.cc` ~240, flip when `nodes[ns1] <
  nodes[0]`) yields a negative normal strain under compression are
  treated as OPEN (normal 0); the Professional orients geometrically when
  continuum elements are attached (all orders equal) and by numbering for
  a free interface, where an opened elastic interface carries 0. Owner
  decision pending (BACKLOG C60).

## Differences with the Professional version

- **Sliding Mohr-Coulomb interface** (C61, class D, 2026-11-28): equal
  interface stress; the Professional global iterations converge slowly
  while the interface slides (first-step vely 0.117 / 0.290 / 0.447 /
  0.4512195 with 2 / 10 / 50 / 200 iterations), the GNU converges in 2
  (0.451220). Guard `test-2026/interface_mc_inertia_slide1`.

- **C87 (resolved 2026-10-21, owner "si, corrige")**: default gap 0
  and no shear on an opened interface, as the Professional 02-08-2026.
  Probes (C60 geometry, four quad4 block pairs, kn = kt = 1000, pulled
  0.01, slid 0.002): no gap record Professional 0 / 0 (GNU before 10 /
  +-2); gap 0 Professional 0 / 0 (GNU before 0 / +-2); gap 1.e20 both
  10 / +-2; compression both -10 / +-2.
- **C89 (class D, owner 2026-11-28)**: Mohr-Coulomb dilatancy with the gap. `iface_mc_dil`
  geometry (c = phi = 0, psi 30 deg, pushed 0.1, slid 5): the analytic
  normal stress is (-0.1 - 5*tan(30 deg))*500 = -1493.376 for any step
  size (tau = 0, the slip is plastic, the left block E 1000 is in series
  with kn 1000). The Professional gives it only with gap >= 10;
  -2971.967 with gap 0, 0.01 or 0.5 and 0 with gap -0.01 (a compressed
  interface reported open). Cause: the gap test `strain_eff > gap` in
  `interface.cc` reads the accumulated relative displacement, which
  contains the opening that the dilatancy itself produces (+1.393 at
  convergence). Since C89 (2026-11-28), when the trial reads open by the
  gap, the law dilates (`tan(phi_flow)` not 0) and the tension limit did
  not open it, the Mohr-Coulomb return is done as closed
  (`dilatant_gap_check`); the interface stays closed if the strain after
  the return (without the dilatant opening of the step) is <= gap,
  otherwise the return is discarded. The GNU gives -1493.376 for the 18
  probes (gap 1e20, 10, 0.5, 0.01, 0, -0.01; dt 1, 0.5, 0.1). Without
  dilatancy or with a trial that reads closed nothing changes. Tests
  `test-2026/interface_mc_dilatancy_gap1` (gap 0, one step) and
  `interface_mc_dilatancy_gap2` (gap -0.01, ten steps); the test-2014
  `iface_mc_dil_1step` target moved from -2.97197 to -1.49338.
- **Strain output records** (owner request 2026-11-28, C152): see the
  user page, section "Output: interface strain records". In the code,
  `rec_strain` (`element_interface_intpnt_strain`,
  `element_interface_strain_average`) is ACCUMULATED since 2026-12-03:
  the `VERSION_NORMAL` value of the step start plus this step's
  `rec_strain_inc` (`du_ip`, the shear divided by 2). It is written to
  `VERSION_NEW` only, so the iterations and the stress-recovery post pass
  of a step add to the same base; step close promotes it.
  `rec_strain_inc` goes to the GNU-only
  `ELEMENT_INTERFACE_INTPNT_STRAIN_INCREMENT` (enum after
  `ELEMENT_INTERFACE_INTPNT_STRAIN`, `database.cc`, sized and allocated in
  `top.cc` with the other output records). `control_reset_interface()`
  (`data.cc`) zeroes the accumulated record and its average for both
  reset kinds; it runs before the element loop of the reset step (see
  "Reset timing" below), so the step accumulates its own increment.
  Probes 2026-12-03 (strain reset at index 5): -3.333e-5 at the reset
  index and -1.333e-4 three steps later in both programs.

## Reset timing (RESET-INTERFACE-TIMING, 2026-12-06)

- `top.cc` `step_start()`: `control_reset_interface( icontrol )` is called
  right after `data()`, only when `first_of_control` (first step of the
  control index), i.e. before the element loop of that step. The call at
  `step_close()` was removed.
- `data.cc` `control_reset_interface()`: both resets zero
  `ELEMENT_INTERFACE_STRAIN_NORMAL`, `ELEMENT_INTERFACE_INTPNT_STRAIN` and
  `ELEMENT_INTERFACE_STRAIN_AVERAGE` (both versions); the full reset also
  zeroes `ELEMENT_INTERFACE_FORCE_NORM`, `_FORCE_TANG`, `_FORCE_TANG2`.
- Measured on the Professional 02-08-2026 (scratch probes, compression +
  shear of a bar2 interface between two quad4 blocks, E 1000, kn = kt =
  1000): full reset at index 5 gives sigma_n -0.1444 at the reset step
  (series closure -6e-4 = 3 s/1000 - 1.667e-4) and -0.2444 three steps
  later; a reset index with 3 steps resets only before the first (full:
  -0.2444 one step after the index; strain: strain output -1.333e-4 over
  four steps). Manual 6.354 / 6.355 do not fix the moment.
- Before: the reset ran at `step_close()` of EVERY step of the index
  (chosen 2026-09-15 so that `creset_iface` read a strain history of 0).
  Professional tests `interface7` (strain -2 -> -1) and `interface10`
  (strain -6e-4 -> 0, its own target) now equal the Professional; the
  `creset_iface` target is the step increment 5.000749828e-4.
- A reset at a control index without time steps (`interface7`: index 15
  between the time step indices 10 and 20) fires in the control step of
  that index, as before. Hardcoded parameters / pending: none.
  `control_restart` keeps the accumulated value, as the Professional
  (`control_restart_interface_history1`: -1.5e-3 / 7.5e-4 in both).
  Not checked: a calculation restarted from a `.dbs` input file
  (`print_only` record);
  `ELEMENT_INTERFACE_STRAIN_NORMAL` is the accumulated history used by the
  gap, tension and Mohr-Coulomb decisions (relative displacement minus the
  dilatant opening).
