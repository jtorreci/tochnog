# Plasticity

This section of the material deformation chapter covers the rate-independent plastic models of the
program: the additive strain split, the yield and flow rules, the local stress return, hardening, and
the state that each model keeps. Viscous and viscoplastic rate laws, damage and creep are treated in the
other-models section of this chapter. Stresses are stored in tension-positive form; several soil and
granular laws work in the geotechnical convention, compression positive, and the code multiplies the
stress and strain tensors by -1 into a `geo_sig` array. The two conventions are named in the equations
below.

## Common notation

The stress invariants used by most laws are computed in `plasti_rule()` in `plasti.cc`:

$$\sigma_m = \tfrac13(\sigma_{11}+\sigma_{22}+\sigma_{33}), \qquad s_{ij} = \sigma_{ij} - \sigma_m \delta_{ij}, \qquad \bar\sigma = \sqrt{\tfrac12 s_{ij}s_{ij}} .$$

The code variables are `sigm`, `sig_dev` and `sig_eq`. The triaxial shear measure used by the
Cam-Clay-like, cap and di Prisco families is

$$q = \sqrt{\tfrac12\left[(\sigma_{11}-\sigma_{22})^2+(\sigma_{22}-\sigma_{33})^2+(\sigma_{11}-\sigma_{33})^2\right]+3\left(\sigma_{12}^2+\sigma_{13}^2+\sigma_{23}^2\right)} = \sqrt3\,\bar\sigma .$$

The mean pressure in the geotechnical convention is $p = -\sigma_m$, positive in compression. Principal
stresses are computed by `yield_principal_stresses()` in `plasti.cc`, which falls back to a Jacobi
rotation when eigenvalues are nearly equal.

## Additive strain split and the local return

In `set_stress()` in `stress.cc` the elastic part of the strain increment is

$$\Delta\varepsilon^e_{ij} = \Delta\varepsilon_{ij} - \Delta\varepsilon^p_{ij} + \Delta\varepsilon^{\theta}_{ij},$$

where the temperature term is present only with `condif_temperature`. The stored plastic strain is
accumulated as `new_epp = old_epp + inc_epp` and the elastic strain as `new_epe = new_ept - new_epp`.
Only `-total` and `-total_piola` without `materi_strain_total` use `matrix_a4b(C, new_epe, new_sig)`
to recompute stress from total elastic strain. `-total_linear`, and `-total` or `-total_piola` when
`materi_strain_total` is initialized, use the incremental update; updated memories also add the elastic
increment to the rotated old stress.

A plastic law supplies two scalar functions of the stress: a yield function
$f(\sigma)$ and a flow potential $g(\sigma)$. The plastic strain rate is

$$\dot\varepsilon^p_{ij} = \dot\lambda\,\frac{\partial g}{\partial\sigma_{ij}}.$$

When $g = f$ the flow is associated; with a separate flow potential it is non-associated. The flow
potential is evaluated by the same law through a second call: several records carry a separate flow
angle (the dilatancy angle $\phi_{\mathrm{flow}}$) or a second parameter set.

All law evaluations go through one routine, `plasti_rule()` in `plasti.cc`, called with a `task`
argument:

- `GET_YIELD_RULE`: evaluate $f$ for every plasticity record of the element
  group and return the largest value in `f` (the sentinel `NO_YIELD_F` =
  -1e10 means that no surface exists). The record with the largest value
  gives `plasti_type`, the active law.
- `GET_FLOW_RULE`: evaluate the flow potential $g$ of the given `plasti_type`.
- `GET_FLOW_RULE_GRAD`: compute the flow direction `dir` by central
  differences of $g$ at step `eps_sig * |sig|`, with `EPS_SIG` = 1e-5; the
  von Mises and di Prisco laws use 1e-2 (`EPS_SIG_VONMISES`,
  `EPS_SIG_DIPRISCO`). The off-diagonal entries are replaced by their
  symmetric part, because the stress tensor is symmetric.

`set_stress()` in `stress.cc` drives the return at an integration point:

1. Build the elastic trial stress from the split above, with the viscosity,
   hyperelastic and damage contributions of the other sections, and apply the
   direct cut-offs first if the group has them (see below).
2. If kinematic hardening is active (`materi_plasti_rho`), test the stress
   $\sigma - \rho$ instead of $\sigma$.
3. Call `plasti_rule()` with `GET_YIELD_RULE`. If the largest $f$ is below
   the tolerance `eps_f`, or no surface exists, the point stays elastic. The
   tolerance is `EPS_F` = 1e-6; for laws whose $f$ is a principal-stress
   measure `plasti_f_tolerance()` raises it to 1e-9 times the stress size.
4. Otherwise iterate the plastic multiplier $\lambda$, starting at
   `EPS_LAMBDA` = 1e-3. Each iteration forms
   `inc_epp = lambda * deps_size * dir` (or `lambda * dtime * dir` for the
   viscoplastic laws), where `deps_size` is the size of the total strain
   increment (floored at `EPS_SIZE` = 1e-3) and `dir` is normalized to unit
   length; it updates the hardening state, rebuilds the elastic strain and
   stress, and evaluates $f$ again. A secant update adjusts $\lambda$; if $f$
   grows or becomes negative, the step is halved towards the previous
   multiplier. Convergence is $|f| <$ `eps_f` or
   $|f - f_{\text{previous}}| <$ `EPS_EPS_F` $\cdot$ `eps_f` (1e-3). The
   iteration limit is `MAX_PLASTI_ITER` = 20000, or the value of
   [materi_plasti_maximum_iterations](../materi_plasti_maximum_iterations.md)
   or `group_materi_plasti_maximum_iterations`.

All surfaces of a group act together: the return runs along the most violated one, and the combination
of the surfaces bounds the admissible region. Corners and edges need special directions, because the
gradient of a single plane misses the neighbouring plane. They are computed in `stress.cc` before the
iteration: `mohr_coul_edge_dir()` and `mohr_coul_edge_return()` for an edge of the classic Mohr-Coulomb
surface, `cone_corner_return()` and `cone_unit_deviator()` for corners with the Drucker-Prager cone,
`druckprag_apex_dir()` for the tensile apex of Drucker-Prager, and `multi_surface_dir()` for the set of
at most three active planes of the tension (Rankine), classic Mohr-Coulomb and Drucker-Prager
combination (Koiter's rule, with non-negative multipliers). When no corner applies, the one-surface
return of the selected law is used.

The result is stored in `materi_strain_plasti` (the general plastic strain) and, if declared, in the
per-model record `materi_strain_plasti_<model>`, filled only in groups that use that model: see
[von Mises](../materi_strain_plasti_vonmises.md), [Mohr-Coulomb](../materi_strain_plasti_mohr_coul.md)
, [Drucker-Prager](../materi_strain_plasti_druckprag.md), [tension](../materi_strain_plasti_tension.md)
, [compression](../materi_strain_plasti_compression.md), [cap](../materi_strain_plasti_cap.md)
, [Cam Clay](../materi_strain_plasti_camclay.md),
[bonded Cam Clay](../materi_strain_plasti_generalised_non_associate_cam_clay_for_bonded_soils.md),
[hardening soil](../materi_strain_plasti_hardsoil.md) and
[di Prisco](../materi_strain_plasti_diprisco.md). The yield value can be stored with `materi_plasti_f`
; the flow direction is documented in [plasti_flow_direction](../plasti_flow_direction.md).

Plasticity can be switched off globally or per timestep with [plasti_apply](../plasti_apply.md) and
[control_plasti_apply](../control_plasti_apply.md), and per group with
[group_plasti_apply](../group_plasti_apply.md); the point then falls back to the elastic response and
keeps its accumulated plastic strain. On a wall (listed in
[group_materi_plasti_bounda](../group_materi_plasti_bounda.md) or
[group_materi_plasti_mpc](../group_materi_plasti_mpc.md)) the friction angle, the dilatancy angle, the
cohesion and the tension limit are reduced by `plasti_wall_factor()`, which defaults to
`BOUNDARY_REDUCTION_FACTOR` = 2/3. The material stiffness of a plastic point can be scaled with
[group_materi_plasti_residual_stiffness](../group_materi_plasti_residual_stiffness.md).

## Hardening and state

### Isotropic hardening

The size of the accumulated plastic strain is integrated in `set_stress()`:

$$\kappa = \int \sqrt{\tfrac12\,d\varepsilon^p_{ij}\,d\varepsilon^p_{ij}}, \qquad \kappa_{\mathrm{shear}} = \int \sqrt{\tfrac12\,\mathrm{dev}(d\varepsilon^p_{ij})\,\mathrm{dev}(d\varepsilon^p_{ij})},$$

updated as `new_kappa = old_kappa + sqrt(0.5 * inc_epp:inc_epp)` when
[materi_plasti_kappa](../materi_plasti_kappa.md) is declared, and `new_kapsh = old_kapsh + ...` from the
deviatoric part when [materi_plasti_kappa_shear](../materi_plasti_kappa_shear.md) is declared. The
`kappa` dof is clamped at zero in `dof.cc`. The Nadai law and the Mohr-Coulomb hardening-softening
variants read
$\kappa$; hardening soil and the cap models use their own plastic strain or history dofs.

### Kinematic hardening

The kinematic hardening tensor is the dof [materi_plasti_rho](../materi_plasti_rho.md) (six components,
`rhoxx` to `rhozz`). After each plastic increment the yield surface origin moves:

$$\boldsymbol{\rho}^{\,\text{new}} = \boldsymbol{\rho}^{\,\text{old}} + h_k\,\Delta\boldsymbol{\varepsilon}^{\,p},$$

where $h_k$ is `group_materi_plasti_kinematic_hardening`. Yield tests and the flow direction are
evaluated at $\boldsymbol{\sigma} - \boldsymbol{\rho}$, so the surface translates in stress space with
the plastic strain. The record requires `materi_stress`, `materi_strain_plasti` and `materi_plasti_rho`
.

### Per-model state

Every model stores its state in dofs declared in the initialization part, or in the shared history block
`hisv` with a per-model name.

| Family | State records and dofs | Routine |
|---|---|---|
| von Mises, Nadai | `materi_plasti_kappa` (`kap`) | `plasti_rule()` |
| Mohr-Coulomb hardening-softening | `kap` or `kapsh` | `mohr_coul_hs_data()`, `plasti_rule()` |
| tension, stress, user | none | `plasti_rule()` |
| cap | table of volumetric plastic strain vs. $p_b$, read with `epp` | `plasti_rule()` |
| cap1 | [materi_plasti_cap1_history](../materi_plasti_cap1_history.md) (`c1his`) | `plasti_rule()`, `set_stress()` |
| Cam Clay | [materi_plasti_camclay_history](../materi_plasti_camclay_history.md) (`cchis0` $e$, `cchis1` $p_0$) or `materi_history_variables 2` | `plasti_rule()` |
| bonded Cam Clay | [materi_plasti_generalised_non_associate_cam_clay_for_bonded_soils_history](../materi_plasti_generalised_non_associate_cam_clay_for_bonded_soils_history.md) (`gencamhis0` $p_s$, `gencamhis1` $p_m$) | `plasti_rule()`, `gencam_yield()`, `gencam_potential()` |
| hardening soil | [materi_plasti_hardsoil_history](../materi_plasti_hardsoil_history.md) (`hshis`), [materi_strain_plasti_hardsoil](../materi_strain_plasti_hardsoil.md) | `plasti_rule()`, `hardsoil_q()`, `hardsoil_failure()`, `hardsoil_flow_dir()` |
| di Prisco | [materi_plasti_diprisco_history](../materi_plasti_diprisco_history.md) or `materi_history_variables 11` / `12` (`dipriscohis0`..) | `plasti_rule()` |
| Gurson, HLC | `materi_void_fraction` (`void`) | `plasti_rule()`, `materi()` |
| incremental TSKH, AITSKH, Cam Clay | `materi_history_variables` (`hisv0`..) | `plasti_incr()` in `plasti_i.cc` |

The yield and flow rules read the hardening dofs from `hist_unknowns`, a copy of the unknown vector of
the previous global iteration, frozen during the local return; the hardening dofs themselves are
`old + increment`. Hardening soil is the exception: its $\gamma_p$ and its mobilized dilatancy angle
use the step-start values, so the surface does not move during the return.

## Metal plasticity

### von Mises and Nadai hardening

`group_materi_plasti_vonmises index sig_y` (one value, the uniaxial yield stress) gives the associated
law

$$f = \sqrt3\,\bar\sigma - \sigma_y .$$

The yield value is constant unless `group_materi_plasti_vonmises_nadai index C kappa_0 n` (three values)
is present; then

$$\sigma_y = \sigma_{y,0} + C\,(\kappa_0 + \kappa)^n ,$$

with $\sigma_{y,0}$ from the von Mises record and $\kappa$ the `materi_plasti_kappa` dof (which the
Nadai record requires). The flow direction is the central difference of $f$ with the larger step
`EPS_SIG_VONMISES` = 1e-2.

### Tension and compression limits

Both laws are associated and act on the principal stresses. `group_materi_plasti_tension index sig_t` is
the Rankine tension cut-off:

$$f = \max_i \sigma_i - \sigma_t .$$

Every principal stress is limited; the flow follows the largest principal direction, and at a corner
with two or three active principal stresses `multi_surface_dir()` returns to all of them. The GNU record
`group_materi_plasti_tension_norm index -yes` selects the older norm criterion,
$f = \sqrt{\sum_{\sigma_i>0}\sigma_i^2} - \sigma_t$, which yields in equal biaxial tension at
$\sigma_t/\sqrt2$. The law can be switched off with
[materi_plasti_tension_apply](../materi_plasti_tension_apply.md).

`group_materi_plasti_compression index sig_y` limits the compressive principal stresses with
$f = \sqrt{\sum_{\sigma_i<0}\sigma_i^2} - \sigma_y$. A simple concrete model combines the
tension cut-off and the compression cut-off, or the compression cut-off with von Mises.

## Frictional and granular plasticity

### Classic Mohr-Coulomb

`group_materi_plasti_mohr_coul index phi c phi_flow` (angles in radians). With $\sigma_{\max}$ and
$\sigma_{\min}$ the largest and smallest principal stress,

$$f = \tfrac12(\sigma_{\max}-\sigma_{\min}) + \tfrac12(\sigma_{\max}+\sigma_{\min})\sin\phi - c\cos\phi .$$

The flow potential has the same form with $\phi_{\mathrm{flow}}$ in place of
$\phi$ (non-associated when the two differ); its cohesion term uses
$c\cos\phi$, which changes only the constant of the potential and not its
gradient. The record requires `materi_stress` and `materi_strain_plasti`. The edge and apex return is
done by `mohr_coul_edge_dir()`, `mohr_coul_edge_return()` and `cone_corner_return()`.

`group_materi_plasti_mohr_coul_hardening_softening index phi_0 c_0 phi_flow_0 phi_1 c_1 phi_flow_1 kappa_crit`
(seven values, radians) varies the friction angles and the cohesion linearly with the hardening variable
from the values at zero to the values at `kappa_crit`, constant beyond. `mohr_coul_hs_data()` performs
the interpolation, using the `kapsh` dof when
[materi_plasti_kappa_shear](../materi_plasti_kappa_shear.md) is declared, else the `kap` dof when
[materi_plasti_kappa](../materi_plasti_kappa.md) is declared, else zero. The same routine is used by the
edge and apex return of `stress.cc`, so both see the same surface.
`group_materi_plasti_mohr_coul_direct_hardening_softening` has the same layout with the angles in
degrees. Softening runs usually need several global iterations per step.

### Legacy Mohr-Coulomb

The records `group_materi_plasti_mohrcoul index phi c phi_flow` and
`group_materi_plasti_mohrcoul_softening index phi_0 c_0 phi_flow_0 phi_1 c_1 phi_flow_1 kappa_crit`
(spelled without the second underscore) are the older three-plane form. In `plasti_rule()` each of the
three principal pairs is a separate surface,

$$f_{ij} = \tfrac12|\sigma_i-\sigma_j| + \tfrac12(\sigma_i+\sigma_j)\sin\phi - c\cos\phi ,$$

with its own flow value using $\phi_{\mathrm{flow}}$, and the tensile apex is a separate surface
(`GROUP_MATERI_PLASTI_MOHRCOUL_APEX`); the return selects the largest value among them.
`group_materi_plasti_mohrcoul_tensioncutoff` switches the apex treatment. The softening variant
interpolates the parameters linearly in the `kap` dof (it requires `materi_plasti_kappa`).

### Drucker-Prager

`group_materi_plasti_druckprag index phi c phi_flow` (alias `group_materi_plasti_druck_prag`, radians)
is the smooth cone:

$$f = 3\alpha\sigma_m + \bar\sigma - K, \qquad \alpha = \frac{2\sin\phi}{(3-\sin\phi)\sqrt3}, \qquad K = \frac{6c\cos\phi}{(3-\sin\phi)\sqrt3}.$$

The flow potential has the same form with $\phi_{\mathrm{flow}}$. The cone ends in tension at the apex
$\sigma_1=\sigma_2=\sigma_3=c\cos\phi/\sin\phi$; a trial beyond it is returned to the apex by
`druckprag_apex_dir()`. Two GNU records change the surface:
`group_materi_plasti_druckprag_tensionlimit 0 -yes` replaces the yield function by
$\bar\sigma - K$ when
$\sigma_m > 0$, and `group_materi_plasti_druckprag_tensioncutoff 0 -yes` selects the older apex cut-off.

### Matsuoka-Nakai

`group_materi_plasti_matsuokanakai index phi c phi_flow` (three values). With the cohesion the stress is
first shifted,
$\tilde\sigma = \sigma - \sigma_0$ with $\sigma_0 = c\cos\phi/\sin\phi$
(zero when $\phi \le 0$), and the invariants of $\tilde\sigma$ are $I_1$,
$I_2$, $I_3$. The yield function reads

$$f = I_3 + \frac{\cos^2\phi}{9-\sin^2\phi}\,I_1 I_2 .$$

The flow rule is not the gradient of $f$, which would lose the shift
$\sigma_0$: it is the Drucker-Prager function with $\phi_{\mathrm{flow}}$,
$g = 3\alpha_{\mathrm{flow}}\sigma_m + \bar\sigma$. The tensile apex at
$\tilde\sigma = 0$ has its own return in `plasti_rule()`. In axisymmetric
compression the surface coincides with Mohr-Coulomb but it is smooth elsewhere.

### Hardening soil

`group_materi_plasti_hardsoil index phi c psi Rf` (four values) is the plastic part of the
hardening-soil model. It requires [group_materi_elasti_hardsoil](../group_materi_elasti_hardsoil.md),
`materi_velocity`, `materi_stress`,
[materi_strain_plasti_hardsoil](../materi_strain_plasti_hardsoil.md) and
[materi_plasti_hardsoil_history](../materi_plasti_hardsoil_history.md). With
$q = \sigma_{\max} - \sigma_{\min}$, the failure shear stress and the
asymptote are

$$q_f = \frac{2\sin\phi\,(-\sigma_3 + c\cot\phi)}{1-\sin\phi}, \qquad q_a = \frac{q_f}{R_f},$$

with $\sigma_3$ the largest algebraic (least compressive) principal stress. The yield value is the
larger of the hyperbola and the Mohr-Coulomb failure line, scaled to strain units:

$$f = \max\left( \frac{q}{E_{50}} - \left(1-\frac{q}{q_a}\right)\left(\frac{2q}{E_{ur}} + \gamma_p\right), \ \frac{q-q_f}{E_{50}} \right).$$

$E_{50}$ and $E_{ur}$ are the power-law moduli of the elastic record at the
current $\sigma_3$,
$E = E_{\mathrm{ref}}((-\sigma_3 + c\cot\phi)/ (\sigma_{\mathrm{ref}} + c\cot\phi))^m$. The
hardening variable $\gamma_p$ is read from the hardsoil plastic strain tensor as
$\gamma_p = |2\varepsilon^p_1 - \mathrm{tr}\,\varepsilon^p|$, with
$\varepsilon^p_1$ the most compressive principal value in the geotechnical
convention; the `materi_plasti_kappa` dof is not used by this law, and an initial contribution can be
added with `control_materi_plasti_hardsoil_gammap_initial`. Below the cohesion base the law has no
yield surface. The flow is the gradient of the Mohr-Coulomb potential
$g = q + \sin\psi_m(\sigma_{\max}+\sigma_{\min})$ with the mobilized dilatancy angle of Rowe,
computed analytically by `hardsoil_flow_dir()`; `hardsoil_sin_psi_mobilized()` evaluates

$$\sin\phi_{cv} = \frac{\sin\phi-\sin\psi}{1-\sin\phi\sin\psi}, \qquad \sin\psi_m = \frac{\sin\phi_m-\sin\phi_{cv}}{1-\sin\phi_m\sin\phi_{cv}},$$

with $\sin\phi_m = q\sin\phi/(q\sin\phi + q_f(1-\sin\phi))$ (capped at
$\sin\phi$, and $\sin\psi_m$ clamped at zero). The flow angle uses the
step-start stress, and the dof `hshis` stores the largest pressure seen.

## Cam-Clay family

All stresses in this family are geotechnical, compression positive, and the shear measure is the
$q$ defined above.

### Modified Cam Clay

`group_materi_plasti_camclay index M kappa lambda [N]` (three values with an optional fourth $N$) requires
`materi_stress`, `materi_strain_plasti` and either `materi_history_variables 2` or
[materi_plasti_camclay_history](../materi_plasti_camclay_history.md). The state is the void ratio
$e$ (`cchis0`) and the preconsolidation pressure
$p_0$ (`cchis1`). The associated yield and flow rule is

$$f = q^2 - M^2\,p\,(p_0-p).$$

With the volumetric strain increment $d\varepsilon_v$ and the volumetric plastic strain increment
$d\varepsilon_v^p$ (compression positive), the evolution during the step is

$$de = -(1+e)\,d\varepsilon_v, \qquad dp_0 = \frac{p_0(1+e)}{\lambda-\kappa}\,d\varepsilon_v^p .$$

The initial $p_0$ comes from the `cchis1` dof; only for legacy inputs that supply the fourth value
$N$ and leave $p_0$ unset is $p_0$ derived as
$p_0 = \exp((N-\kappa\ln p - (1+e))/(\lambda-\kappa))$.

### Generalized bonded Cam Clay

`group_materi_plasti_generalised_non_associate_cam_clay_for_bonded_soils` (11 values: $\mu_f$,
$\alpha_f$, $M_f$, $\mu_g$, $\alpha_g$, $M_g$, $\rho_s$,
$\xi_s$, $\rho_m$, $\xi_m$, $k$) is the Lagioia-Puzrin-Potts surface for
bonded soils. It requires `materi_stress`, `materi_strain_plasti` and
[materi_plasti_generalised_non_associate_cam_clay_for_bonded_soils_history](../materi_plasti_generalised_non_associate_cam_clay_for_bonded_soils_history.md)
. The stress and pressure are shifted,

$$p^* = p + p_t, \qquad p_c = p_s + p_m + p_t, \qquad p_t = k\,p_m .$$

The yield function is `gencam_yield()` in `plasti.cc`. For
$p^* \ge 0.05\,p_c$,

$$f = p_c\left(\ln\frac{p^*}{p_c} + I(\eta)\right), \qquad I(\eta) = \int_0^\eta \frac{e}{Q(e)}\,de, \qquad Q(e) = (1-\mu_f)e^2 + \mu_f(1-\alpha_f)M_f e + \mu_f\alpha_f M_f^2,$$

with $\eta = q/p^*$; near and beyond the apex two continuous extensions with the same sign and zero set
keep the return finite at $p^* \to 0$. The flow potential `gencam_potential()` has the same form with
the flow parameters
$\mu_g$, $\alpha_g$, $M_g$ (non-associated when they differ). The history
evolves during the step as

$$p_s^{\text{new}} = p_s\exp\!\left(\rho_s (\Delta\varepsilon_v^p + \xi_s\Delta\varepsilon_s^p)\right), \qquad p_m^{\text{new}} = p_m\exp\!\left(-\rho_m (|\Delta\varepsilon_v^p| + \xi_m\Delta\varepsilon_s^p)\right),$$

with $\Delta\varepsilon_s^p$ the deviatoric equivalent plastic strain increment. Initially
$p_s > 0$ and $p_m \ge 0$ are required.

## Cap models

### Cap

`group_materi_plasti_cap index c phi alpha R` followed by a table of pairs volumetric plastic strain and
hydrostatic compression yield stress
$p_b$. The table is interpolated with `table_xy()` at the absolute volumetric plastic strain from the `epp`
dofs. With $p = -\sigma_m$ and
$t = \sqrt3\,\bar\sigma$,

$$p_a = \frac{p_b - R c}{1 + R\tan\phi}, \qquad f = \sqrt{(p-p_a)^2 + \left(\frac{R\,t}{1+\alpha-\alpha/\cos\phi}\right)^2} - R\,(c + p_a\tan\phi).$$

The flow is associated. The cap is meant to be combined with a shear law such as Drucker-Prager or
Mohr-Coulomb. It requires `materi_stress` and `materi_strain_plasti`; the table replaces the hardening
law.

### Cap1

[group_materi_plasti_cap1](../group_materi_plasti_cap1.md) (eight values, read in the order $c$,
$\phi$, $M$, $\lambda^*$, $\kappa^*$, $K_{ref}$,
$p_{ref}$, $m$; $\phi$ in radians) requires
[materi_plasti_cap1_history](../materi_plasti_cap1_history.md). With the cap history dof `c1his`
(stored negated, read as $p_c = |c1his|$):

$$p^* = p + c\cot\phi, \qquad p_c^* = p_c + c\cot\phi, \qquad f = \frac{q^2}{M^2} + p^*\,(p^* - p_c^*).$$

Both $f$ and the flow potential equal this expression (associated). The hardening is applied in
`set_stress()` with the converged plastic strain of the step:

$$\Delta p_c = \Delta\varepsilon^p_{cv}\,\frac{K_{ref}}{\lambda^*/\kappa^* - 1}\left(\frac{p_c + c\cot\phi}{p_{ref}}\right)^m ,$$

with $\Delta\varepsilon^p_{cv} = -\mathrm{tr}\,\Delta\varepsilon^p$ clamped at zero, so unloading does
not reduce the cap. The factor is applied when
$\lambda^* > \kappa^*$ and the reference constants are positive; without the
cap record in the group the dof stays constant.

## Porous plasticity: Gurson and HLC

Both models are associated, use the void fraction dof `materi_void_fraction` (`void`) as the state, and
require `materi_stress`, `materi_strain_plasti` and `materi_void_fraction`.

`group_materi_plasti_gurson index sig_y q1 q2 q3` (four values) gives, with the void fraction
$\nu$,

$$f = \frac{3\bar\sigma^2}{\sigma_y^2} + 2q_1\nu\cosh\!\left(\frac{3q_2\sigma_m}{2\sigma_y}\right) - \left(1 + q_3^2\nu^2\right).$$

`group_materi_plasti_hlc index sig_y m21 m22 m23 m1` (five values, the Hau-Liu-Chang model) gives

$$m_{20} = (m_{21} - m_{22}\nu)\exp(m_{23}\sigma_m/\sigma_y), \qquad f = \frac{3\bar\sigma^2}{\sigma_y^2} + \left(1+\frac{1}{m_{20}}\right)\nu m_1 \exp\!\left(\frac{3\sigma_m}{2\sigma_y}\right) - 1 .$$

In both cases the void fraction evolves with the plastic volume change. In `materi()` the weak form of
the evolution equation
$\dot\nu = (1-\nu)\,\nu\,\mathrm{tr}\,\dot\varepsilon^p$ is assembled as
`volume * h_lump * (1-void) * void * trace(inc_epp)` into the right-hand side of the void dof, and
`dof.cc` clamps the dof to $[0,1]$.

## Anisotropic soil plasticity: di Prisco

`group_materi_plasti_diprisco index gamma beta_f_hat b_p c_p t_p thetahat_c thetahat_e ksi_c ksi_e beta_f0`
(ten values) is the non-associated di Prisco model with an internal rotation tensor. It requires
`materi_stress`, `materi_strain_plasti` and eleven history variables (`materi_history_variables 11` or
[materi_plasti_diprisco_history](../materi_plasti_diprisco_history.md)). The history holds the rotation
axes $\chi_{ij}$ (nine components, normalized),
$\beta$ and $r_c$ (stored negated); a zero $\chi$ tensor is an input error.
The record `group_materi_plasti_diprisco_rt` adds a constant $r_t$.

The stress and the plastic strain are read in the geotechnical convention. With
$r = \sigma_{ij}\chi_{ij}$, $s_{ij} = \sigma_{ij} - r\chi_{ij}$ and
$\eta_{ij} = \sqrt3\,s_{ij}/(r+r_t)$, the invariants
$J_{2\eta} = \eta_{ij}\eta_{ij}$ and $J_{3\eta} = \eta_{ij}\eta_{jk}\eta_{ki}$
give the yield function and the flow function

$$f = 3\beta_f(\gamma-3)\ln\left|\frac{r+r_t}{r_c+r_t}\right| - \gamma J_{3\eta} + \tfrac94(\gamma-1)J_{2\eta}, \qquad g = 9(\gamma-3)\ln\left|\frac{r+r_t}{r_c+r_t}\right| - \gamma J_{3\eta} + \tfrac94(\gamma-1)J_{2\eta},$$

with $\beta_f = \hat\beta_f + (\beta_{f0}-\hat\beta_f)e^{-\beta t_p}$. The load angle $\theta$ and the
factors $\xi$, $\hat\theta$ are interpolated between their compression and extension values with the
Lode angle of the stress; they drive the evolution of $r_c$, $\beta$ and $\chi$ in the history part of
`plasti_rule()`. The density variant
[group_materi_plasti_diprisco_density](../group_materi_plasti_diprisco_density.md) (22 values: ten
loose, ten dense, $e_l$, $e_d$) interpolates the ten parameters between the loose and dense sets with
the weight
$w = (e_l - e)/(e_l - e_d)$ clamped to $[0,1]$, and evolves the void ratio
by $e^{\text{new}} = e + (1+e)\mathrm{tr}\,\Delta\varepsilon$ as history variable 12. The model is
typically combined with the Lade elasticity.

## Stress-defined and user surfaces

`group_materi_plasti_stress index sig_y` (one value) bounds the principal stress vector by its length,
$f = \sqrt{\sum_i \sigma_i^2} - \sigma_y$. It is associated and requires `materi_stress` and
`materi_strain_plasti`.

`group_materi_plasti_user index -yes` calls `user_plasti(1, ...)` for the yield function and
`user_plasti(2, ...)` for the flow potential. The routine receives the user data values, the unknowns,
the history arrays and the stress, and returns the function value `f`. In `user.cc` the supplied
`user_plasti()` is a stub that stops with an error, so a working user law must replace it in the source.
The record requires `materi_stress` and `materi_strain_plasti`.

## Direct cut-offs

The direct laws are one-shot spectral or plane cut-offs applied to the elastic stress before the plastic
return in `set_stress()`. They do not use the plastic iteration; their plastic strain is reconstructed
afterwards by `direct_plastic_strain()` as
$\Delta\varepsilon^p = C^{-1}(\sigma_{\text{before}}-\sigma_{\text{after}})$,
with the elastic stiffness of the point (see [direct_plastic_strain](../direct_plastic_strain.md)).

- [group_materi_plasti_mohr_coul_direct](../group_materi_plasti_mohr_coul_direct.md)
  (`phi c phi_flow`): without a plane normal it is the full spectral
  Mohr-Coulomb cut-off,
  $f = \tfrac12(\sigma_1-\sigma_3) + \tfrac12(\sigma_1+\sigma_3)\sin\phi - c\cos\phi$,
  applied in one shot along the flow direction of $\phi_{\mathrm{flow}}$;
  with a plane normal (`_normal` or `_normal_automatic`, see the reference
  page) it limits the traction on that plane.
- `group_materi_plasti_tension_direct index sig_t`: the principal stress cap
  $\sigma_i \le \sigma_t$; if it is absent while the Mohr-Coulomb direct
  record is present, $\sigma_t = 0$.
- `group_materi_plasti_compression_direct index sig_y`: the principal
  compression cap $\sigma_i \ge \sigma_y$, applied in
  `materi_compression_cutoff()`.
- `group_materi_plasti_mohr_coul_direct_visco`,
  `group_materi_plasti_tension_direct_visco` and
  `group_materi_plasti_compression_direct_visco` (one value, a relaxation
  time $t_m$): the cut relaxes with the factor $1 - e^{-\Delta t/t_m}$.
- `group_materi_plasti_mohr_coul_direct_wall` and
  `group_materi_plasti_tension_direct_wall` give the parameters used on a
  wall; without them the wall factor scales the angles, the cohesion and the
  tension limit.
- `group_materi_plasti_pressure_limit` and
  `group_materi_plasti_coord_limit` switch the direct laws off when the
  pressure or the vertical coordinate exceeds a limit.

The routines are `materi_direct_full_mc()` and `materi_direct_cutoff()` for the Mohr-Coulomb and tension
cut-offs, `materi_compression_cutoff()` for the compression cut-off, and `direct_plastic_strain()` for
the plastic strain. The yield value of a direct law on the final stress is reported in the yield value
dof.

## Incremental models in `plasti_i.cc:plasti_incr`

Three models bypass the local return of `set_stress()` and are integrated by `plasti_incr()` in
`plasti_i.cc` with a forward Euler scheme, an error control and automatic substepping. They require
`options_element_dof -yes` unless the group uses maximal integration points, and store their state in
the shared history variables:

- `group_materi_plasti_tskh` (record with the parameters of the 3-SKH model)
  requires `group_materi_elasti_tskh`; the history is the void ratio, the
  isotropic state variable $I_0$ and two bounding-surface tensors.
- `group_materi_plasti_aitskh` is the anisotropic variant, using the
  mobilized friction and dilatancy factors of the AI3-SKH model; it is not
  available in 1D and requires 2D or 3D.
- [group_materi_plasti_camclay_incremental](../group_materi_plasti_camclay_incremental.md)
  (four values $M$, $\kappa$, $\lambda$, $N$) is the Cam Clay law of the
  section above with an incremental integration over the substeps.

The scheme is chosen by `group_materi_plasti_incremental_fesubsteps` (fixed number of substeps) or
`group_materi_plasti_incremental_feerror` (error-controlled, the default);
`group_materi_plasti_incremental_maxsubsteps` and `_minsubsteps` bound the substepping, `_usematrix`
selects the symmetric flow-equals-normal matrix of the update for the equation solver,
`_eraserecenthistory` resets the history at time zero and `_printf` prints the yield value of the law for
one element. The history arrays must be declared with `materi_history_variables`. The accumulated
$\kappa$,
$\kappa_{\mathrm{shear}}$ and the cap1 history are updated in `set_stress()` after
`plasti_incr()` returns, as in the standard branch; the number of substeps is available in
`materi_plasti_incremental_substeps`.

## Plastic heat generation

`group_materi_plasti_heatgeneration` turns part of the plastic work into heat. With the record value
$c_p$, `materi()` adds

$$
q_p = c_p\,\frac{\boldsymbol\sigma:\Delta\boldsymbol\varepsilon^p}{\Delta t}
$$

to the thermal right-hand side of the integration point when `condif_temperature` is active. The stress
is the new stress of the step and $\Delta\boldsymbol\varepsilon^p$ is the plastic strain increment of the
return, so the source is the plastic work rate per unit volume scaled by the record value. The record
requires `materi_stress`, `materi_strain_plasti` and `condif_temperature`.

## Rate laws and Professional differences

Viscoplastic rate laws (`group_materi_plasti_visco_power`, `group_materi_plasti_visco_exponential` and
their per-name forms) reuse the same yield surface and the same `plasti_rule()`; their rate equation
and the return in $\lambda$ are described in the other-models section. A group can carry several yield
surfaces, but the viscoplastic step follows the single most violated surface with its rate law. The
Professional program can activate more than one surface in the same step for some combinations; this
program does not implement a simultaneous multi-surface viscoplastic return. The limitation is tracked
as `C116-VISCO-MULTI-SURFACE` in [DIVERGENCES-PROFESSIONAL](../../DIVERGENCES-PROFESSIONAL.md).

## Example

A 1D bar in tension with elastic-perfectly plastic von Mises behaviour: length 1, Young's modulus 2,
Poisson ratio 0, uniaxial yield stress 0.8. The right end moves with velocity 1 for a total time 1.0 in
two steps of 0.5, so the total axial strain is 1.0. The elastic limit strain is 0.8/2 = 0.4. Because the
von Mises flow is deviatoric, the plastic increment has zero trace: with $e^p_{xx} + 2e^p_{yy} = 0$ and
$\sigma_{xx}-\sigma_{yy} = 0.8$, the final state is
$\sigma_{xx} = 1.2$,
$\sigma_{yy} = \sigma_{zz} = 0.4$, $e^p_{xx} = 0.4$ and
$e^p_{yy} = e^p_{zz} = -0.2$, which the target records check.

```tochnog
echo -no
number_of_space_dimensions 1
materi_velocity
materi_displacement
materi_strain_total
materi_strain_plasti
materi_stress
end_initia
node 1  0
node 2  1
element 1  -bar2 1 2
bounda_dof 0  1 -velx
bounda_time 0  0.
bounda_dof 1  2 -velx
bounda_time 1  1.
group_type 0  -materi
group_materi_elasti_young 0  2.0
group_materi_memory 0  -total_linear
group_materi_plasti_vonmises 0  0.8
control_timestep 0  0.5 0.5
control_timestep 1  0.5 0.5
target_item 0 -node_dof 2 -sigxx
target_value 0 1.2 1.e-4
target_item 1 -node_dof 2 -sigyy
target_value 1 0.4 1.e-4
target_item 2 -node_dof 2 -eppxx
target_value 2 0.4 1.e-4
target_item 3 -node_dof 2 -eppyy
target_value 3 -0.2 1.e-4
end_data
```

The run exits 0 when all four targets match; `tn.log` then has no error line.

## Sources

- Dennis Roddeman, *Tochnog Manual 3.0* (2014), section 3.2.3
  "Elasto-Plasticity": background for the additive strain split, the yield
  and flow rules, isotropic and kinematic hardening and the model family
  descriptions, adapted where verified against the current source.
- Current source: `plasti.cc` (`plasti_rule()`, `mohr_coul_hs_data()`,
  `hardsoil_q()`, `hardsoil_failure()`, `hardsoil_sin_psi_mobilized()`,
  `hardsoil_flow_dir()`, `gencam_yield()`, `gencam_potential()`,
  `yield_principal_stresses()`), `plasti_i.cc` (`plasti_incr()`,
  `Camclay_incremental`, `Tskh_general_plasti`), `stress.cc`
  (`set_stress()`, `plasti_f_tolerance()`, `multi_surface_dir()`,
  `mohr_coul_edge_dir()`, `cone_corner_return()`, `druckprag_apex_dir()`,
  `materi_direct_full_mc()`, `materi_direct_cutoff()`,
  `materi_compression_cutoff()`, `direct_plastic_strain()`), `materi.cc`,
  `dof.cc`, `input.cc`, `check.cc` and the record tables in `db_records.cc`.
- The example is adapted from
  `validation-suite/test-2026/group_materi_plasti_tension_vonmises1.dat` with
  the tension law removed and the analytic von Mises target.
