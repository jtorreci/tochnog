# Material deformation and flow

This chapter explains how Tochnog combines kinematics and constitutive laws in a material group. It is a
narrative guide, not a replacement for the keyword reference in Part II.

## Chapter map

- [Elasticity](theory_material_elasticity.md) presents isotropic, transversely isotropic, pressure- and
  strain-dependent, and hyperelastic laws.
- [Plasticity](theory_material_plasticity.md) presents yield surfaces, flow rules, hardening, direct stress
  cut-offs, and incremental plasticity drivers.
- [Other material models](theory_material_other.md) presents viscosity, viscoelasticity, viscoplasticity,
  damage, creep, thermal expansion, hypoplasticity, and user constitutive interfaces.

The same group can combine contributions from these pages. The input records select the contributions; the
initialization records select the state that must be stored.

## Balance of momentum

The material equation is the local balance of linear momentum. With density $\rho$, material velocity $v_i$,
stress $\sigma_{ij}$, gravity $g_i$, and another prescribed volume force $f_i$, write

$$
\rho \dot v_i = \frac{\partial \sigma_{ij}}{\partial x_j} + \rho g_i + f_i .
$$

Tension is positive and compression is negative in the continuum stress stored by Tochnog. Some soil-model
equations locally reverse this convention; those equations say so explicitly. For example, a pressure written
as $p=-(\sigma_{xx}+\sigma_{yy}+\sigma_{zz})/3$ is positive in compression.

The finite-element material pass does not solve this partial differential equation directly. In `materi.cc`,
`materi()` integrates the internal force, its consistent tangent, inertia, gravity, and optional material
damping at the integration points. `get_materi_density()` supplies $\rho$ and `force_gravity_calculate()`
supplies $g_i$. A `group_materi_damping` value adds a velocity-proportional term. Other load records provide
the remaining external forces.

For a coupled groundwater group, `materi()` adds pore pressure to the three normal components before forming
the momentum residual. The constitutive routines update effective skeleton stress; `total_new_sig` is the
stress used for total-stress equilibrium. An undrained capacity can add a local pressure increment instead.

## Deformation and material memory

The memory record determines the reference configuration, the strain measure, and the rotation applied to
state tensors. It does not select an elastic or plastic law. See
[the default memory rule](../group_materi_memory_default.md) for what happens when the record is absent.

For total displacement $u_i$, the total deformation gradient is

$$
F_{ij} = \delta_{ij} + \frac{\partial u_i}{\partial X_j} .
$$

For an updated step of size $\Delta t$, `set_deften_etc()` in `materi.cc` forms the incremental deformation
gradient from the velocity gradient on the current geometry:

$$
F^{\Delta}_{ij} = \delta_{ij} + \Delta t\,\frac{\partial v_i}{\partial x_j} .
$$

The polar decomposition is $F=RU$, where $R$ is a rotation and $U$ is the symmetric right stretch. The memory
options use these tensors as follows.

| Memory | Strain and rotation used by the material update |
|---|---|
| `-updated` | Incremental polar decomposition $F^\Delta=R^\Delta U^\Delta$; $\Delta\varepsilon=U^\Delta-I$, with rotation of old and new state. |
| `-updated_without_rotation` | Linear incremental strain $\tfrac12(F^\Delta+F^{\Delta T})-I$; no polar rotation. This is a legacy GNU option. |
| [-updated_linear](../group_materi_memory_updated_linear.md) | Linear incremental strain on the current geometry; no stress rotation. |
| [-updated_jaumann](../group_materi_memory_updated_jaumann.md) | Linear incremental strain; first-order rotation $R^\Delta=I+\tfrac12(F^\Delta-F^{\Delta T})$. |
| [-updated_area](../group_materi_memory_updated_area.md) | The same constitutive strain and rotation rules as `-updated_linear`; its distinct loaded-area semantics belong to the incremental driver. |
| `-total` | Total polar decomposition $F=RU$ and total strain $U-I$. |
| `-total_piola` | Green--Lagrange strain $E=\tfrac12(F^TF-I)$ and the corresponding Piola stress transformation. |
| [-total_linear](../group_materi_memory_total_linear.md) | Total linear strain $\varepsilon=\tfrac12(F+F^T)-I$; the stress update uses the difference between its new and old values. |

The small-strain choices are `-total_linear`, `-updated_linear`, `-updated_area`, and the legacy
`-updated_without_rotation`. `-updated_jaumann` also uses linear strain but retains a first-order rotation.
The polar and Green--Lagrange choices are intended for finite deformation.

`set_deften_etc()` adds the axisymmetric circumferential term when required and then calls
`strain_settlement_creep()` for the optional settlement model. It returns `inc_ept` and `new_ept`, the total
strain increment and accumulated total strain. Elastic and plastic strains are derived from these quantities
in `stress.cc`, `set_stress()`:

$$
\Delta\varepsilon^e = \Delta\varepsilon^t-\Delta\varepsilon^p,
\qquad
\varepsilon^e_{n+1}=\varepsilon^t_{n+1}-\varepsilon^p_{n+1}.
$$

A thermal strain increment is subsequently added with the sign required to subtract free thermal expansion
from the mechanical strain. See [Other material models](theory_material_other.md).

## Stress measures and state rotation

`materi()` carries stress `sig`, elastic strain `epe`, total strain `ept`, plastic strain `epp`, backstress
`rho`, intergranular strain `epi`, Maxwell-chain stresses, damage, and model-specific history variables.
Only the state selected in the initialization part is present.

Before `set_stress()` is called, old tensors are mapped to the configuration in which the constitutive law is
evaluated. Total Piola memory uses $F^{-1}$ and the volume ratio $J=\det F$ for the stress transformation;
total memory uses $R^{-1}$. The small-strain updated and total-linear paths copy the old stress without a
polar back-rotation. After the constitutive update, `materi()` rotates or transforms the new state to the
configuration required by the selected memory.

With `materi_damage`, the ordinary stress degrees of freedom hold damaged stress. A separate integration-point
record holds effective, undamaged stress. This prevents damage from being applied repeatedly to an already
damaged old stress.

## Order of the constitutive update

For each integration point, `materi()` and `set_stress()` perform the following relevant operations:

1. Read material data and old integration-point state, then select the memory rule.
2. Build deformation gradients, total strain, strain increments, and rotations in `set_deften_etc()`.
3. Map old stress and other tensor state to the constitutive configuration.
4. In `set_stress()`, construct the elastic tangent. This includes the selected linear, transversely
   isotropic, nonlinear, or user-supplied elastic contributions.
5. For an incremental TSKH, AITSKH, or Cam-Clay input, call `plasti_incr()` in `plasti_i.cc`. Otherwise,
   perform the elastic trial and local elastoplastic or viscoplastic return.
6. Within the stress update, add user stress, hypoplasticity, hydrostatic compressibility, hyperelasticity,
   viscosity, and Maxwell-chain viscoelasticity in that order. Evaluate damage after these effective-stress
   contributions. The yield test then uses the resulting stress, including the direct cut-off and corner
   handling where selected.
7. Apply `materi_stress_null()`, update user history and activation stiffness, and add tendon stiffness.
8. Map the new constitutive state back to the element configuration, add pore or undrained pressure for
   equilibrium, and assemble internal force and tangent contributions.

This order matters. For example, thermal expansion changes mechanical elastic strain before the elastic
stress is evaluated, while damage scales the effective stress after elasticity and viscosity have been
combined. The section pages give the equations of each contribution.

## A small-strain elastic bar

This complete input exercises total-linear kinematics, the additive state update, and one elastic stress
contribution. The right node moves at constant velocity $10^{-3}$ for one unit of time. Thus
$\varepsilon_{xx}=10^{-3}$ and, with $E=2$, the expected stress is $\sigma_{xx}=0.002$.

```tochnog
echo -no
number_of_space_dimensions 1
materi_velocity
materi_displacement
materi_strain_total
materi_stress
end_initia
node 1 0
node 2 1
element 1 -bar2 1 2
group_type 0 -materi
group_materi_elasti_young 0 2.0
group_materi_memory 0 -total_linear
bounda_dof 0 1 -velx
bounda_time 0 0 0 1 0
bounda_dof 1 2 -velx
bounda_time 1 0 0.001 1 0.001
control_timestep 0 1 1
target_item 0 -node_dof 2 -sigxx
target_value 0 0.002 1.e-8
target_item 1 -node_dof 2 -eptxx
target_value 1 0.001 1.e-8
end_data
```

The run exits successfully only if both target checks pass. The same displacement and strain framework is used
by the nonlinear examples in the next sections.

## Sources

- Dennis Roddeman, *Tochnog Manual 3.0* (2014), sections 3.2 and 3.2.1, for the material-balance and memory
  presentation. The equations and the current defaults above were checked against `materi.cc`,
  `materi_memory_default()` in `general.cc`, and `set_stress()` in `stress.cc`.
- Current implementation: `materi.cc`, `materi()` and `set_deften_etc()`; `stress.cc`, `set_stress()`;
  `plasti_i.cc`, `plasti_incr()`.
