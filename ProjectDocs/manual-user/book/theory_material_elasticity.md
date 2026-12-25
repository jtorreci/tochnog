# Elasticity

Elasticity supplies the reversible part of the material response. Tochnog evaluates an elastic stiffness
tensor $C$ and combines it with other constitutive contributions; it does not require every material group
to use the same law.

## Elastic stress and stiffness

In `stress.cc`, `set_stress()` assembles `C` and `Cmem`, then calls `C_matrix()` or `C_matrix_lade()` in
`elasti.cc`. For an incremental memory, the elastic trial is

$$
\sigma^{\mathrm{trial}} = \sigma_n^{\mathrm{rot}} + C:\Delta\varepsilon^e .
$$

For a total formulation without `materi_strain_total`, it is instead evaluated from total elastic strain:
$\sigma=C:\varepsilon^e$. The plasticity algorithm can replace the trial stress by a returned stress. General
anisotropic records are added after the built-in elastic laws.

The ordinary isotropic records are `group_materi_elasti_young` and
[group_materi_elasti_poisson](../group_materi_elasti_poisson.md). With $E$ and $\nu$, define

$$
\lambda=\frac{E\nu}{(1+\nu)(1-2\nu)}, \qquad
\mu=\frac{E}{2(1+\nu)}, \qquad
\sigma=\lambda\,\operatorname{tr}(\varepsilon^e)I+2\mu\varepsilon^e .
$$

`C_matrix()` constructs the corresponding normal and shear entries. A membrane uses the plane-stress form;
for example, $C_{xxxx}=E/(1-\nu^2)$ rather than $\lambda+2\mu$. In one dimension the membrane stiffness is
$E$. The admissible Poisson ratio is checked by the input validation; in particular, the isotropic shear and
bulk formulas must not be used at their singular values.

`group_materi_elasti_compressibility` is a separate contribution in
`set_stress()`, not a replacement for the deviatoric elastic law. For a linear memory it adds
$\operatorname{tr}(\Delta\varepsilon^e)/k_c$ to each normal stress, where $k_c$ is the record value. This is
useful for nearly incompressible fluid models when combined with viscosity.

## Transverse isotropy

A transversely isotropic material has one distinct material direction $a$ and two transverse directions $b$
and $c$. `C_matrix()` implements two input forms:

| Record | Data and implementation |
|---|---|
| `group_materi_elasti_transverse_isotropy` | Direction $a$ followed by $C_{aaaa}$, $C_{bbbb}$, $C_{aabb}$, $C_{abab}$, and $C_{bcbc}$. `C_matrix()` constructs a local frame and rotates the local tensor into global axes. |
| `group_materi_elasti_transverse_isotropy_grahoul` | A single anisotropy factor $\alpha$, used with Young's modulus and Poisson's ratio. The normal and shear entries contain factors $\alpha$ and $\alpha^2$; the unique axis is $y$ in two dimensions and $z$ in three dimensions. |

For the general form, the remaining independent entries follow from transverse symmetry:

$$
C_{cccc}=C_{bbbb},\qquad C_{acac}=C_{abab},\qquad C_{bbcc}=C_{bbbb}-2C_{bcbc}.
$$

The local-to-global transformation is

$$
C_{ijkl}=Q_{pi}Q_{qj}Q_{rk}Q_{sl}C'_{pqrs},
$$

with the orthonormal direction matrix constructed in `C_matrix()`. The same index transformation is used for
a user-supplied general stiffness tensor.

## Nonlinear moduli

The following laws are selected in `set_stress()`. Unless stated otherwise, the resulting $E$ and $\nu$ are
passed to `C_matrix()`; the routine does not integrate a separate scalar stress law.

### Strain-dependent Young's modulus

`group_materi_elasti_young_polynomial` uses the coefficients $a_i$ in

$$
E=\sum_i a_i\,\lVert\varepsilon^t\rVert^i,
$$

where the norm is `array_size(new_ept)`, the Euclidean norm of the stored total-strain array. Poisson's ratio
comes from `group_materi_elasti_poisson`.

The records `group_materi_elasti_volumetric_young_order` and
`group_materi_elasti_volumetric_young_values` fit a polynomial to volumetric data. `set_stress()` evaluates
its derivative and converts it to a Young's modulus using
`group_materi_elasti_volumetric_poisson`. The strain used in the fit is capped at the last tabulated strain.

`group_materi_elasti_young_strainstress` uses a pressure-dependent polynomial below `linear_ept`, logarithmic
decay between `linear_ept` and `zero_ept`, and zero above `zero_ept`. After plastic straining, its fifth value
replaces the polynomial scale. This law is evaluated directly in `set_stress()`.

### Pressure-dependent Young's modulus and Poisson's ratio

[The six-parameter Young power law](../group_materi_elasti_young_power.md) is

$$
E=E_0+E_1\left(\frac{p}{p_1}\right)^\alpha,
\qquad p=-\frac{\sigma_{xx}+\sigma_{yy}+\sigma_{zz}}{3},
$$

followed by the lower and upper limits $E\leftarrow\max(E,E_2)$ and $E\leftarrow\min(E,E_3)$. The record
order is `E0 E1 E2 E3 p1 alpha`. This law replaces a separately specified constant Young stiffness in the
same group; the two stiffness tensors are not added. The Professional adds both stiffnesses instead; the
difference is tracked as `C36` in
[DIVERGENCES-PROFESSIONAL.md](../../DIVERGENCES-PROFESSIONAL.md).

[The Poisson power law](../group_materi_elasti_poisson_power.md) is

$$
\nu=\nu_0+\nu_1\left|\frac{p}{p_1}\right|^\alpha,
\qquad \nu\leftarrow\min(\nu,\nu_2),
$$

with record order `nu0 nu1 nu2 p1 alpha`. It replaces the Poisson ratio used to construct the elastic tensor.
The example below exercises this replacement.

Other modifiers in `set_stress()` are:

- [group_materi_elasti_shear_factor](../group_materi_elasti_shear_factor.md), which multiplies only the shear
  blocks of `C` and `Cmem`;
- [group_materi_elasti_stress_pressure_history_factor](../group_materi_elasti_stress_pressure_history_factor.md),
  which scales the complete elastic tensor on unloading and reloading;
- [group_materi_elasti_k0](../group_materi_elasti_k0.md) with `control_materi_elasti_k0 -yes`, which uses
  $\nu=K_0/(1+K_0)$ and caps $K_0$ at 0.95;
- `group_materi_elasti_young_user`, which obtains $E$ from `user_young()` in `user.cc`.

### Lade elasticity

[group_materi_elasti_lade](../group_materi_elasti_lade.md) supplies three constants to `C_matrix_lade()`.
In the notation of that routine,

$$
J_2=s:s,\qquad X=(-I_1)(-I_1)+a_2|J_2|,\qquad B=a_1X^{a_3},
$$

where `I1` is the mean-stress argument passed by `set_stress()` and $s$ is `sig_dev`. The routine constructs
a compliance tensor containing $1/B$ and its stress derivative, then numerically inverts the compliance to
obtain stiffness. `set_stress()` solves a local fixed point so that the modulus is evaluated at the end-of-step
stress. Lade elasticity rejects a separate Poisson record and is unavailable for a membrane stress state.

### Cam-Clay, hardening soil, TSKH, and small strain

These elastic laws are normally paired with their corresponding plastic models:

- `group_materi_elasti_camclay_g` or `group_materi_elasti_camclay_poisson` uses
  $K=(1+e)p/\kappa$ and either a prescribed $G$ or $\nu$. Then $E=2G(1+\nu)$.
  [A pressure lower bound](../group_materi_elasti_camclay_pressure_min.md) can prevent nonpositive bulk
  stiffness near zero pressure.
- [group_materi_elasti_hardsoil](../group_materi_elasti_hardsoil.md) uses pressure powers for first-loading
  $E_{50}$ and unloading/reloading $E_{ur}$. With confinement base $b=-\sigma_3+c\cot\phi$,
  $E_{50}=E_{50}^{ref}(b/(\sigma_{50}^{ref}+c\cot\phi))^m$, with the analogous expression for $E_{ur}$.
  `set_stress()` chooses the branch from the pressure history and the estimated end-of-step pressure.
- `group_materi_elasti_tskh` computes $G=A p^n R_0^m$ and $K=p/\kappa$ for the TSKH or AITSKH incremental
  driver. The isotropic or Grahoul transversely isotropic conversion is then applied.
- `group_materi_elasti_smallstrain` computes pressure-dependent reference $G_0$ and $K_0$, reduces them by
  shear and volumetric strain powers, and stores the resulting $G$ and $K$ in two history variables.

All four families are implemented in `set_stress()`, with their yield or incremental counterparts in
`plasti.cc` and `plasti_i.cc`.

## General anisotropic stiffness

[group_materi_elasti_c](../group_materi_elasti_c.md) accepts the 81 components $C_{ijkl}$ in row-major
three-by-three tensor order. `group_materi_elasti_c_direction` optionally supplies three local directions.
`set_stress()` normalizes those directions, rotates the tensor by the same four-factor expression shown above,
and adds it to the other elastic contributions. It rejects membrane plane-stress condensation.

## Hyperelasticity

Hyperelastic laws define a strain energy $W$ rather than a linear modulus. In `hyperela.cc`, `hyper_law()`
forms the right Cauchy--Green invariants

$$
I_1=\operatorname{tr}C,\quad I_3=\det C,\quad J=\sqrt{I_3},\quad
J_1=I_1I_3^{-1/3},\quad J_2=I_2I_3^{-2/3}.
$$

`hyper_stress()` obtains stress components by central differences of $W$ with respect to $C$.
`hyper_Cmat()` similarly differentiates stress to obtain `Chyper` when `group_materi_hyper_stiffness` is
`-yes`. Use `-total` or `-total_piola` for a finite-deformation hyperelastic calculation: with any other
memory `hyper_stress()` returns without a stress, so the hyperelastic contribution is silently left out.

The additive energy contributions implemented by `hyper_law()` are:

| Model record | Energy $W$ |
|---|---|
| [group_materi_hyper_besseling](../group_materi_hyper_besseling.md) | $K_1(J_1-3)^\alpha+K_2(J_2-3)$ |
| `group_materi_hyper_blatz_ko` | $\tfrac{G}{2}[I_1-3+\tfrac{2}{\beta}(J^{-\beta}-1)]$ |
| `group_materi_hyper_mooney_rivlin` | $K_1(J_1-3)+K_2(J_2-3)$ |
| `group_materi_hyper_neohookean` | $K_1(J_1-3)$ |
| `group_materi_hyper_reducedpolynomial` | $\sum_iK_i(J_1-3)^i$ |
| `group_materi_hyper_volumetric_linear` | $\tfrac{K}{2}(J-1)^2$ |
| `group_materi_hyper_volumetric_murnaghan` | $\tfrac{K}{\beta}[\tfrac{1}{\beta-1}J^{-\beta}+1]J$ |
| `group_materi_hyper_volumetric_simotaylor` | $\tfrac{K}{2}[(J-1)^2+(\ln J)^2]$ |
| `group_materi_hyper_volumetric_ogden` | $\tfrac{K}{\beta}[\tfrac{1}{\beta}(J^{-\beta}-1)+\ln J]$ |
| `group_materi_hyper_volumetric_polynomial` | $\sum_i\tfrac{K_i}{2}(J-1)^{2(i+1)}$ |

`hyper_law()` sums all active contributions and clamps a negative total energy to zero. The keyword spellings
above are the record names consumed by the source, including `reducedpolynomial` without an underscore.

[Borja--Tamagnini elasticity](../group_materi_elasti_borja_tamagnini.md) has a direct stress law in
`hyperelasticity()`. With $\varepsilon_v=\operatorname{tr}\varepsilon^e$, deviator $e$, the deviatoric
equivalent strain $\varepsilon_s=\sqrt{\tfrac23\,e:e}$ and $\Omega=-\varepsilon_v/\widehat k$,

$$
\mu=G_0+\alpha p_r e^\Omega,\qquad
p=-p_r e^\Omega\left(1+\frac{3\alpha\varepsilon_s^2}{2\widehat k}\right),
\qquad \sigma=pI+2\mu e .
$$

Its analytic tangent is placed in `Chyper`. The tracked Professional difference for this law is indexed as
`BORJA-TAMAGNINI` in [DIVERGENCES-PROFESSIONAL.md](../../DIVERGENCES-PROFESSIONAL.md); it is a different law
implementation, not a missing GNU model.

## Example: pressure-dependent Poisson ratio

A unit `quad4` element is confined horizontally and compressed vertically. The pressure-dependent $\nu$
replaces the value 0.3 in the ordinary Poisson record. The target window is the verified response of the
self-checking input; it uses 100 steps of $0.005$ to a final time of $0.5$.

```tochnog
echo -no
number_of_space_dimensions 2
materi_velocity
materi_velocity_integrated
materi_stress
end_initia
node 1 0 0
node 2 1 0
node 3 0 1
node 4 1 1
element 1 -quad4 1 2 3 4
group_type 0 -materi
group_materi_elasti_young 0 1000
group_materi_elasti_poisson 0 0.3
group_materi_elasti_poisson_power 0 0.2 0.1 0.5 1 1
group_materi_memory 0 -updated_linear
bounda_dof 0 -ra 1 3 -ra -velx
bounda_dof 1 -ra 2 4 -ra -velx
bounda_dof 2 -ra 1 2 -ra -vely
bounda_dof 3 -ra 3 4 -ra -vely
bounda_time 0 0 0 100 0
bounda_time 1 0 0 100 0
bounda_time 2 0 0 100 0
bounda_time 3 0 -0.0024 100 -0.0024
control_timestep 0 0.005 0.5
control_timestep_iterations 0 8
post_point 1 0.5 0.5
target_item 1 -post_point_dof 1 -sigxx
target_value 1 -0.4389 0.005
target_item 2 -post_point_dof 1 -sigyy
target_value 2 -1.4101 0.005
end_data
```

The lateral stress remains compressive and is smaller in magnitude than the vertical stress. The targets make
the example self-checking when it is run by the documentation example runner.

## Sources

- Dennis Roddeman, *Tochnog Manual 3.0* (2014), sections 3.2.2, 3.2.6, and 3.2.8, for the elasticity and
  strain-energy presentation. The current six-parameter Young power law, record spellings, and equations were
  checked against the implementation rather than copied from the historical manual.
- Current implementation: `stress.cc`, `set_stress()`; `elasti.cc`, `C_matrix()` and `C_matrix_lade()`;
  `hyperela.cc`, `hyperelasticity()`, `hyper_stress()`, `hyper_Cmat()`, and `hyper_law()`.
- Executable example adapted from `validation-suite/test-2026/elasti_poisson_power_replace1.dat`.
