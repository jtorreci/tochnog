# Other material models

The models on this page add rate dependence, damage, prescribed eigenstrain, or a direct rate-type stress law.
They are combined in `set_stress()` in the order described in [Material deformation and flow](theory_material.md).

## Newtonian viscosity

[group_materi_viscosity](../group_materi_viscosity.md) selects a Newtonian viscous stress in
`viscosit.cc`, `viscous_stress()`. With dynamic viscosity $\mu_v$ and velocity gradient
$\partial v_i/\partial x_j$, define

$$
D_{ij}=\frac12\left(\frac{\partial v_i}{\partial x_j}+
\frac{\partial v_j}{\partial x_i}\right),
\qquad \sigma^v_{ij}=2\mu_vD_{ij}.
$$

For an incremental formulation, `set_stress()` adds the difference between the new and old viscous stress.
For a total formulation, it adds the new value. A nearly incompressible fluid model normally combines this
deviatoric contribution with `group_materi_elasti_compressibility`; the chapter's balance equation then gives
a Stokes-like model. `group_materi_stokes` controls the separate flow-system selection and does not replace
the viscous stress law.

`group_materi_viscosity_heatgeneration -yes` computes dissipation per unit volume,

$$
q_v=2\mu_vD:D,
$$

which `materi()` assembles into the thermal right-hand side. `group_materi_viscosity_user -yes` calls
`user_viscosity()` in `user.cc`; the shipped user routine is a programming hook, not a ready-made non-Newtonian
law. `control_materi_viscosity_apply -no` suppresses the viscous contribution for the selected timestep.

## Linear viscoelasticity: parallel Maxwell chains

[A Maxwell chain](../group_materi_maxwell_chain.md) contains a spring of modulus $E_m$ in series with a dashpot
of relaxation time $t_m$. Initialize `materi_maxwell_stress` with the number of chains and supply pairs
`E_m t_m` in `group_materi_maxwell_chain`. All chains use the Poisson ratio of their material group.

`viscoela.cc`, `visco_elasticity()`, forms $C_m$ from $E_m$ and $\nu$, then applies the exact exponential
update for a constant strain rate over the step:

$$
\Delta s_m=\left(\frac{t_m}{\Delta t}C_m:\Delta\varepsilon^e-s_{m,n}\right)
\left(1-e^{-\Delta t/t_m}\right),
$$

$$
s_{m,n+1}=s_{m,n}+\Delta s_m .
$$

Here $s_m$ is `new_msig[m]`. The chain stress is added to the total stress in a total formulation; its
increment is added in an incremental formulation. The chain stiffness also contributes to the membrane
tangent. Under constant uniaxial strain rate $r$, the scalar form is

$$
s_m(t)=E_m t_m r\left(1-e^{-t/t_m}\right)
$$

from zero initial chain stress. The example below checks this expression.

`group_materi_maxwell_chain_nonlinear` is not a functional alternative: `visconon.cc`,
`visco_elastiticity_nonlinear()`, is an empty stub. Use only the linear chain record for a computed
viscoelastic response.

## Viscoplasticity

Viscoplasticity gives a finite plastic strain rate while the stress remains outside a rate-independent yield
surface. It modifies the local return in `stress.cc`, `set_stress()`; `plasti.cc`, `plasti_rule()` still
supplies the yield function and flow direction. The plastic increment is $\Delta\varepsilon^p=\lambda\Delta t
\,d$, where $d$ is `plasti_dir` and $\lambda$ solves the scalar rate equation $\lambda=\dot\lambda(f)$.

[The exponential law](../group_materi_plasti_visco_exponential.md) uses positive constants $\gamma$ and
$\alpha$:

$$
\dot\lambda=\gamma(-\mathrm{pressure})\exp\left(\min(\alpha f,L)\right).
$$

The cap $L$ is `group_materi_plasti_visco_exponential_limit`, with default 3. In this expression `pressure`
is the mean-stress variable used by `set_stress()`, so $-\mathrm{pressure}$ is positive in compression.

[The power law](../group_materi_plasti_visco_power.md) is

$$
\dot\lambda=\eta\left\langle\frac{f}{f_{ref}}\right\rangle^p,
$$

where $\langle x\rangle=\max(x,0)$ by default. The two-value record sets $f_{ref}=1$; the legacy third value
supplies it explicitly. `group_materi_plasti_visco_always -yes` removes the Macaulay bracket and evaluates
the plain power also below yield.

The `_name` and `_value` or `_values` companions select rate parameters by plastic model:
`group_materi_plasti_visco_power_name` with `group_materi_plasti_visco_power_value`, and
`group_materi_plasti_visco_exponential_name` with `group_materi_plasti_visco_exponential_values`.
`materi_plasti_visco_apply` and `control_materi_plasti_visco_apply` can disable the rate update.

A simultaneous multi-surface viscoplastic return is not implemented. The local update returns along the
surface selected as most violated, not along all active surfaces at once. This restriction is recorded as
`C116-VISCO-MULTI-SURFACE` in [DIVERGENCES-PROFESSIONAL.md](../../DIVERGENCES-PROFESSIONAL.md).

## Mazars damage

Damage reduces effective stress and tangent by a scalar $d$:

$$
\sigma=(1-d)\sigma^{\mathrm{eff}},\qquad 0\leq d\leq1 .
$$

In `damage.cc`, `damage()` dispatches to `damage_mazars()` for
[group_materi_damage_mazars](../group_materi_damage_mazars.md). The six input values are
$\varepsilon_0,A_t,B_t,A_c,B_c,\beta$. Compute principal elastic strains $\varepsilon_i$, the norm
$\varepsilon_{size}$ of all principal strains, and

$$
\varepsilon_{eq}=\gamma\sqrt{\sum_i\langle\varepsilon_i\rangle^2}.
$$

The implementation obtains $\gamma$ from the negative entries in the first three positions of the stored
stress array (`xx`, `xy`, and `xz` in three dimensions), not from all principal stresses. If their sum is
$S_-$ and their squared sum is $Q_-$, then $\gamma=-\sqrt{|Q_-|}/S_-$; when $|S_-|\leq10^{-6}$, $\gamma=1$.

Above $\varepsilon_0$, the tension and compression candidates are

$$
d_t=1-\frac{\varepsilon_0}{\varepsilon_{eq}}(1-A_t)
-A_t\exp[-B_t(\varepsilon_{eq}-\varepsilon_0)],
$$

$$
d_c=1-\frac{\varepsilon_0}{\varepsilon_{eq}}(1-A_c)
-A_c\exp[-B_c(\varepsilon_{eq}-\varepsilon_0)],
$$

each clamped to $[0,1]$. With $\alpha=(\varepsilon_{eq}/\varepsilon_{size})^2$ clamped to $[0,1]$,

$$
d_{new}=d_t\alpha^\beta+d_c(1-\alpha)^\beta,
\qquad d_{new}\leftarrow\max(d_{new},d_{old}).
$$

`set_stress()` evaluates damage after elasticity, hypoplasticity, hyperelasticity, viscosity, and Maxwell
stress, then scales both stress and membrane tangent. The yield test sees damaged stress. The separate
effective-stress integration-point record prevents repeated multiplication of old damaged stress.
`materi_damage_apply` and `control_materi_damage_apply` freeze damage and disable the scaling when switched
off. The equivalent-strain difference from the Professional is indexed as `C7` in
[DIVERGENCES-PROFESSIONAL.md](../../DIVERGENCES-PROFESSIONAL.md).

## Settlement creep

[The settlement records](../strain_settlement_parameters.md) add an eigenstrain increment in
`materi.cc`, `strain_settlement_creep()`, before elastic and plastic strain are separated. The six parameters
of `strain_settlement_parameters` are `time_global_start time_plus Ar t_ref n lateral`. For elapsed active
time $t$, define

$$
\varepsilon_c(t)=A_r\frac{(t/t_{ref})^n}{t_{plus}+(t/t_{ref})^n},
\qquad \Delta\varepsilon_c=\varepsilon_c(t)-\varepsilon_c(t-\Delta t).
$$

`strain_settlement_diagram`, `_diagram_dof`, and `_diagram_number` can interpolate one of the parameters 1
through 5 from a nodal dof. `strain_settlement_element_group` restricts the selected groups.

The literal current increment assembly is important. The routine adds $\Delta\varepsilon_c$ to the vertical
component, which is `yy` in one and two dimensions and `zz` in three dimensions. The `xx` component
receives `lateral` times the increment in one, two, and three dimensions; `yy` receives the same lateral
contribution in two and three dimensions; and `zz` receives the increment a second time in three
dimensions. The vertical increment is therefore $\Delta\varepsilon_c$ in one dimension,
$(1+\mathrm{lateral})\Delta\varepsilon_c$ in two dimensions and $2\Delta\varepsilon_c$ in three
dimensions, while $\Delta\varepsilon_{xx}=\mathrm{lateral}\,\Delta\varepsilon_c$ in every dimension. This
differs from the routine comment that describes only one vertical addition; the equations here follow the
executable code.

Hypoplastic and viscoelastic models provide other forms of creep through their own state evolution; they do
not call `strain_settlement_creep()`.

## Thermal expansion

[Linear thermal expansion](../group_materi_expansion_linear.md) is included only when `condif_temperature`
is active. In `set_stress()`, coefficient $\alpha_T$ gives diagonal eigenstrains

$$
\Delta\varepsilon^T_{ii}=-\alpha_T(T_{n+1}-T_n),\qquad
\varepsilon^T_{ii,n+1}=-\alpha_TT_{n+1}.
$$

These are added to `inc_epe` and `new_epe`, respectively. Thus a free temperature increase reduces the
mechanical elastic strain and produces the usual positive thermal expansion. The thermal tangent is added by
`materi()`.

[Volume expansion](../group_materi_expansion_volume.md) has a different effect: `materi()` multiplies the
material density used for body forces by $1-\beta_VT$. It does not create the thermal strain described above.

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

## Hypoplasticity and SANISAND

Hypoplasticity is a direct rate-type relation, not a return to one of the yield surfaces in `plasti_rule()`.
Schematically, its stress rate has a linear and a nonlinear strain-rate contribution,

$$
\dot\sigma=\mathcal L(T,e):\dot\varepsilon+
\mathcal N(T,e)\,\lVert\dot\varepsilon\rVert,
$$

where the tensors depend on effective stress $T$, void ratio $e$, and the selected extension. The exact
kernels are in `hypo.c`, `masin_basic.c`, `masin.c`, and `masin_visco.c`. `hypoplas.cc`,
`hypoplasticity()`, translates records, tensor layout, history state, and tangents between those kernels and
`set_stress()`. These models reject a total constitutive formulation.

### Von Wolffersdorff and Niemunis variants

| Records | Current implementation |
|---|---|
| [group_materi_plasti_hypo_wolfersdorff](../group_materi_plasti_hypo_wolfersdorff.md) | Eight-parameter basic law, `hypo_()` with `hypo_type = 0`. |
| `group_materi_plasti_hypo_lowangles` | Ten-parameter low-angle extension, `hypo_type = 1`. |
| [group_materi_plasti_hypo_niemunis_visco](../group_materi_plasti_hypo_niemunis_visco.md) | Nine-parameter viscous law, `hypo_type = 2`; its OCR record and control set the initial state. |
| [group_materi_plasti_hypo_intergranularstrain](../group_materi_plasti_hypo_intergranularstrain.md) | Niemunis--Herle intergranular strain state `epi`, with $R,m_R,m_T,\beta_r,\chi$ passed to the kernel. |
| [group_materi_plasti_hypo_strain_isa](../group_materi_plasti_hypo_strain_isa.md) | ISA extension of the Wolffersdorff law, with back strain and accumulated-strain integration-point state. |
| `group_materi_plasti_hypo_cohesion` | Normal-stress shift passed as `cohesion` to `hypo_()`. |
| `group_materi_plasti_hypo_pressuredependentvoidratio` | Pressure-dependent initial void ratio in the basic kernel. |
| [group_materi_plasti_hypo_minimum_void_ratio](../group_materi_plasti_hypo_minimum_void_ratio.md) | Lower bound on void ratio. |
| [group_materi_plasti_hypo_void_ratio_linear](../group_materi_plasti_hypo_void_ratio_linear.md) | Selects linear or exact void-ratio updating. |
| `group_materi_plasti_hypo_wolffersdorff_niemunis` | Additional $\nu$ and $z$ parameters for the Niemunis extension. |

Substepping is controlled by `materi_plasti_hypo_substepping` and its per-timestep control;
`materi_plasti_hypo_substepping_order` selects first- or second-order integration. The ISA record is valid
only with the basic Wolffersdorff model.

### Masin clay families

[The basic Masin record](../group_materi_plasti_hypo_masin.md) uses five parameters
$\phi_c,\lambda^*,\kappa^*,N,r$. `group_materi_plasti_hypo_masin_clay` uses $\nu_{pp}$ in the last position.
The dispatch in `hypoplasticity()` selects the basic `masin_basic_umat()` or HCEA `masin_umat()` kernel for
legacy state, and the corresponding step-doubling route in `hypo_()` for the `materi_plasti_hypo_history`
layout. At least eight history variables are required.

The same dispatch covers:

- `group_materi_plasti_hypo_masin_structure` and `group_materi_plasti_hypo_masin_clay_structure` for
  sensitivity degradation;
- `group_materi_plasti_hypo_masin_ocr` and `group_materi_plasti_hypo_masin_clay_ocr` with their apply
  controls;
- `group_materi_plasti_hypo_masin_clay_advanced_parameters` and the source-spelled
  `group_materi_plasti_hypo_masin_clay_avanced_direction` for anisotropy and loading direction;
- `group_materi_plasti_hypo_strain_intergranular_masin_clay` for clay intergranular strain;
- `group_materi_plasti_hypo_masin_clay_visco` for the Niemunis viscous kernel and
  `group_materi_plasti_hypo_masin_clay_visco_jm` for the Jerman--Masin kernel in `masin_visco.c`.

### SANISAND

[group_materi_plasti_sanisand](../group_materi_plasti_sanisand.md) calls `sanisand_umat()` in `sanisand.c`.
The model uses 19 parameters and 36 history slots for backstress, void ratio, fabric, reversal memory, and
integration state. The wrapper passes the raw tensors because the kernel performs the soil-mechanics sign
conversion. It returns the updated stress, state, and `Chypo` tangent to `set_stress()`.

## Undrained pressure and user routines

`group_materi_undrained_capacity` enables an element-local storage update in `materi()`. For capacity $C_u$,
the undrained pressure increment is

$$
\Delta p_u=\frac{\operatorname{tr}(\Delta\varepsilon^t)}{C_u}.
$$

It is accumulated per integration point and added to normal total stress for equilibrium. The constitutive
stress degrees of freedom retain effective skeleton stress. `control_materi_undrained_apply` can disable the
update.

The remaining extension points are `user_sigma()` and `user_plasti()` in `user.cc`, `stress_umat()` in
`stress.cc`, and `user_materi_history_variable()` in `user.cc`. They require user programming; their presence
in the input does not define a constitutive equation by itself. `group_materi_umat_pardiso_decompose` only
controls a Professional solver detail and is accepted without effect here, as indexed under
`UMAT-PARDISO-DECOMPOSE` in [DIVERGENCES-PROFESSIONAL.md](../../DIVERGENCES-PROFESSIONAL.md).

The Professional incremental-driver material-point experiment machinery is also absent. In particular, the
loaded-area distinction associated with `-updated_area` is not available in an ordinary GNU calculation. See
[the memory note](../group_materi_memory_updated_area.md) and the divergence index.

## Example: analytic Maxwell relaxation

Two `quad4` elements share one homogeneous vertical strain rate of $-0.01$. One Maxwell chain has
$E_m=7000$ and $t_m=0.3$. At $t=1$, the analytic chain stress is

$$
7000(0.3)(-0.01)(1-e^{-1/0.3})=-20.2508461397.
$$

The ordinary elastic stress is $-70$, so the total vertical stress is $-90.2508461397$.

```tochnog
echo -no
number_of_space_dimensions 2
materi_velocity
materi_displacement
materi_stress
materi_strain_total
materi_maxwell_stress 1
end_initia
node 1 0 0
node 2 1 0
node 3 2 0
node 4 0 1
node 5 1 1
node 6 2 1
element 1 -quad4 1 2 4 5
element 2 -quad4 2 3 5 6
bounda_dof 0 1 -velx -vely
bounda_time 0 0. 0. 1.e10 0.
bounda_dof 1 2 -vely
bounda_time 1 0. 0. 1.e10 0.
bounda_dof 2 3 -vely
bounda_time 2 0. 0. 1.e10 0.
bounda_dof 3 4 -vely
bounda_time 3 0. -0.01 1.e10 -0.01
bounda_dof 4 5 -vely
bounda_time 4 0. -0.01 1.e10 -0.01
bounda_dof 5 6 -vely
bounda_time 5 0. -0.01 1.e10 -0.01
group_type 0 -materi
group_materi_elasti_young 0 7.e3
group_materi_elasti_poisson 0 0.
group_materi_memory 0 -total_linear
group_materi_maxwell_chain 0 7.e3 0.3
control_timestep 10 0.1 1.
target_item 0 -node_dof 1 -1msigyy
target_value 0 -2.02508461397e+01 2.0e-05
target_item 1 -node_dof 5 -1msigyy
target_value 1 -2.02508461397e+01 2.0e-05
target_item 2 -node_dof 6 -sigyy
target_value 2 -9.02508461397e+01 9.0e-05
end_data
```

The three targets independently check the chain state at two points and the combined stress at a loaded node.

## Sources

- Dennis Roddeman, *Tochnog Manual 3.0* (2014), sections 3.2.3, 3.2.4, 3.2.5, 3.2.7, and 3.2.9 through 3.2.11,
  for the plastic heat generation, the hypoplastic, damage, thermal, viscoelastic, viscoplastic, and viscosity
  presentation. All equations
  above were checked against the current routines; the settlement and newer hypoplastic variants are documented
  from the current source alone.
- Current implementation: `viscosit.cc`, `viscous_stress()`; `viscoela.cc`, `visco_elasticity()`;
  `visconon.cc`, `visco_elastiticity_nonlinear()`; `stress.cc`, `set_stress()`; `damage.cc`, `damage()` and
  `damage_mazars()`; `materi.cc`, `strain_settlement_creep()` and `materi()`; `hypoplas.cc`,
  `hypoplasticity()`; `hypo.c`, `masin_basic.c`, `masin.c`, `masin_visco.c`, and `sanisand.c`.
- Executable example adapted from `validation-suite/test-2026/maxwell_relaxation_analytic1.dat`.
