# group_materi_plasti_bounda / group_materi_plasti_bounda_factor

Reducción de la fricción de materiales granulares en paredes (manual
Professional 6.231/6.232). Alias Professional de los records GNU
`group_materi_plasti_boundary`/`group_materi_plasti_boundary_factor`
(resolución en db_number, database.cc).

## Semántica (6.231/6.232)

- `group_materi_plasti_bounda <index> <i0> <i1> ...`: los valores son los
  ÍNDICES de los records `bounda_dof` que definen las paredes: "an
  element is on a wall when at least one of the velocities
  (displacements) of the element is prescribed (via bounda_dof)".
- `group_materi_plasti_bounda_factor <index> <factor> [<factor_i1> ...]`:
  factor de reducción (default 2./3. cuando el record está pero el factor
  no; con un solo valor se aplica a todas las paredes). Un factor 0 =
  pared lisa (sin fricción).
- Se reduce phi, phi_flow y c (mohr_coul / mohr_coul_direct / druck_prag
  / hardsoil), M (camclay) o los incrementos desviadores
  (hypo_*).

## Implementación

### Wall detection (group.cc, C115 2026-12-09)

`group_materi_plasti_boundary_evaluate(nodes, nnol, element_group,
plasti_on_boundary)` (called by elem.cc once per element before the
integration-point loop): the element is on the wall when a velocity or
displacement part (`vel_indx..vel_indx+ndim`, `dis_indx..dis_indx+ndim`)
of one of its nodes is bounded (`NODE_BOUNDED`) by a LISTED record
(`NODE_BOUNDED_INDEX`, written by `bounda()` for every bounded dof part;
the last record wins when two records bound the same part). It then
returns `PLASTI_WALL_BOUNDA + k` (tochnog.h, 3 + k), k the position of the
matching index in the list. Before C115 any bounded node counted,
whatever record bounded it, and a listed value also matched the element
groups of the elements around the node (legacy semantics, removed).
Professional 02-08-2026 probes c115 (two quad4, Mohr-Coulomb): only the
listed index counts, element groups never.

### Factor consumption (C114, 2026-11-06)

- Incremental laws (`plasti.cc`, `plasti_rule`): `phi`, `phi_flow` and `c`
  times the factor at the five Mohr-Coulomb-type sites (mohr_coul, its
  hardening/softening variant, druckprag, matsuokanakai, legacy mohrcoul).
  The factor comes from `plasti_wall_factor(gr, plasti_on_boundary)`
  (group.cc): `group_materi_plasti_mpc_factor` for a wall found through
  mpc records (`plasti_on_boundary` 2), else value k of
  `group_materi_plasti_boundary_factor` (data_length DATA_ITEM_SIZE since
  C115), the last value when the list is shorter; default
  `BOUNDARY_REDUCTION_FACTOR` 2/3.
- Direct laws (`stress.cc`): `materi_direct_full_mc` and
  `materi_direct_cutoff` use the `_wall` record when present (no factor on
  top), else phi, c and phi_flow times `direct_wall_factor()` (a wrapper of
  `plasti_wall_factor()`).
- Before C114 the cohesion was not reduced in `plasti.cc`, the spectral
  direct mode ignored the factor and the plane mode had default 1 and did
  not reduce phi_flow. Professional 02-08-2026 probes (t3/c2) fixed the
  rule: an explicit group with phi and c times 2/3 reproduces the wall
  result exactly (Mohr-Coulomb, hardening/softening, Drucker-Prager, both
  direct modes).

## Validación (2026-09-07)

A/B discriminante (compresión + cortante, modo plano con normal (0,1),
`-total_linear`): sin el record la fricción aguanta (sigxy = 2500 =
elástico: max_fric = 4228 > 2500); con
`group_materi_plasti_bounda 0 10` (10 = índice del bounda_dof que fija
los nodos inferiores) y factor 0, sigxy = 0 (pared lisa). El mecanismo
completo (detección por bounda_dof + factor en runtime) está activo.

## Estado de los tests del corpus

- mohr_coul_direct8: parsea, la reducción de pared se aplica, pero queda
  RUNFAIL por la cinemática `-updated` del default GNU con el incremento
  de cortante 100 % (rotación polar; la versión `-total_linear` pasa).
  Detalle en group_materi_plasti_mohr_coul_direct.md.
- Wall code for the Mohr-Coulomb-type laws of `plasti.cc` and the direct
  laws of `stress.cc` (C114), plus since C115 (2026-12-09):
  - camclay: `plasti.cc` plasti_rule, `m *= plasti_on_boundary_factor`
    (Professional: wall run = M*2/3 given explicitly, test
    `group_materi_plasti_bounda_camclay1`);
  - hardsoil: `plasti.cc` plasti_rule, the reduced phi and c enter only
    the failure stress `hs_qf` (`hs_phi_f`, `hs_base_f`); E50 / Eur keep
    the input c (Professional other/hardsoil1: c 0 = phi*2/3 with psi
    unchanged; c 10 close to, not equal to, phi and c *2/3 explicit, the
    same pattern as the GNU), test `group_materi_plasti_bounda_hardsoil1`;
  - hypo: `stress.cc` set_stress after `hypoplasticity()`, the deviatoric
    part of the increment `new_sig - sig_before` times
    `plasti_wall_factor`; the volumetric part and the tangent `Chypo` are
    unchanged. Professional other/hypo1 with a wall: -820.890 (dt 0.001),
    -824.146 (dt 0.0001); GNU -825.128, -824.828 with the former 2 %
    substepping. Since 2026-12-13 (step doubling, see
    `materi_plasti_hypo_substepping`) the GNU gives -820.890156 and
    -824.146 (path to 2e-5), so the wall rule itself was right. Test
    `group_materi_plasti_bounda_hypo1` (target = Professional).
- Tension (C115, 2026-12-10): `plasti.cc` GROUP_MATERI_PLASTI_TENSION
  block, `sig_yield *= plasti_on_boundary_factor` on a wall. Professional
  02-08-2026 probe c115t (1D bar, strength 1): wall 0.666667, factors
  `0.5 0.9` 0.5, wall through index 1 only 0.666667; GNU before 1. Not
  applied to `group_materi_plasti_stress` or von Mises (not probed).
- Hypo gap, measured 2026-12-10 (scratch c115h), resolved 2026-12-13 by
  the Professional substepping scheme (BACKLOG C115): with a wall the GNU and
  the Professional agree to the no-wall difference up to t 0.01; the gap
  opens near the critical state. Factor sweep (Professional / GNU, end
  sigyy): none -862.929 / -862.926, 0.9 -862.957 / -864.113, 2/3 -820.890
  / -825.128, 0.5 -747.060 / -752.900; 20 iterations change neither.
  Refuted as the Professional rule: the reduction per accepted kernel
  substep (-828.083), the deviatoric strain input scaled (-860.573), the
  tangent `Chypo` reduced too (-825.189), and an explicit phi_c with
  tan(phi_c) times the factor (-536.698).
- Detection and per-index factors = Professional since C115 (tests
  `group_materi_plasti_bounda_index1`, `_group1`, `_factor_index1`).
