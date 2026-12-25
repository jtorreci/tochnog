# group_materi_elasti_lade

Stress-dependent hypoelastic law of Lade for granular materials.

**Status:** complete

## Description

`group_materi_elasti_lade` defines a stress-dependent elastic stiffness of Lade for a material
group. The stiffness grows with the mean stress and depends on the deviatoric stress through the
three parameters `B`, `R` and `lambda`. In practice `B` and `lambda` come from an isotropic
unloading test and `R` from an unloading standard triaxial compression test; for a loose sand, for
example, `B = 1028`, `R = 0.25` and `lambda = 0.28`. The law is typically used with the di Prisco
plasticity model of sands ([group_materi_plasti_diprisco_density](group_materi_plasti_diprisco_density.md)),
but it also works alone or with other plasticity models.

The stiffness of a step is evaluated with the stress at the end of the step: the code solves the
elastic trial stress `sig = sig_start + C(sig) : inc_ept` by a local fixed point (at most 50
passes). With a plastic point the same fixed point is repeated with the elastic strain increment
`inc_epe`, so the modulus belongs to the stress after the plastic return. With the di Prisco law the
return is also repeated until the flow direction that follows from that stiffness no longer
changes; with other plastic laws the flow direction comes from the elastic trial of the step.

## Syntax

```
group_materi_elasti_lade index B R lambda
```

One record per element group with three floating-point values.

## Parameters

| Parameter | Meaning |
|---|---|
| `index` | Integer element-group index. |
| `B` | Stiffness scale of the Lade compliance. |
| `R` | Weight of the deviatoric stress in the stress-dependent factor and in the compliance. |
| `lambda` | Exponent of the stress-dependent factor. |

The record has no default values. It cannot be combined with
[group_materi_elasti_poisson](group_materi_elasti_poisson.md); if that record exists in the group
the run stops with `GROUP_MATERI_ELASTI_POISSON cannot be used with GROUP_MATERI_ELASTI_LADE.`
It is not available with `group_materi_membrane -yes`; the run stops with
`Error: GROUP_MATERI_ELASTI_LADE not available for membrane stress state.`

## Example

An axisymmetric element is compressed while its right edge moves outwards, starting from an initial
stress of `-100` in all normal components. The check reads `sigxx = 16.37057389` and
`sigyy = -606.41072125` at node 1 after 400 steps of `0.00001`.

```tochnog
echo -no
number_of_space_dimensions 2
materi_velocity
materi_displacement
materi_strain_total
materi_stress
end_initia
node 1 0. 0.
node 2 1. 0.
node 3 0. 1.
node 4 1. 1.
element 1 -quad4 1 2 3 4
bounda_time 0 0 0 100 0
bounda_time 1 0 0 100 0
bounda_time 2 0 -1. 100 -1.
bounda_time 3 0 0.5 100 0.5
bounda_unknown 0 -ra 1 3 -ra -velx
bounda_unknown 1 -ra 1 2 -ra -vely
bounda_unknown 2 -ra 3 4 -ra -vely
bounda_unknown 3 -ra 2 4 -ra -velx
group_type 0 -materi
group_axisymmetric 0 -yes
group_materi_memory 0 -total_linear
group_materi_elasti_lade 0 1028. 0.25 0.28
control_reset_dof 1 -sigxx -sigyy -sigzz
control_reset_value_constant 1 -100.
control_timestep 20 0.00001 0.004
control_timestep_iterations 20 3
target_item 1 -node_dof 1 -sigxx
target_value 1 16.37057389 1.e-5
target_item 2 -node_dof 1 -sigyy
target_value 2 -606.41072125 1.e-4
end_data
```

## Notes

- `db_records.cc` `db_records_initialize()` defines the three-value record. `check.cc` `check()`
  requires `materi_stress`, `materi_velocity` and `materi_strain_total`.
- `elasti.cc` `C_matrix_lade()` builds the compliance tensor of the law from the mean stress `I1`
  and the deviatoric stress, using the factor `X = I1^2 + R |dev:dev|` and the modulus scale
  `B X^lambda`, and inverts it to the stiffness. When `X` is smaller than `1e-12` it returns zero
  stiffness.
- `stress.cc` `set_stress()` solves the end-of-step fixed point; the converged Lade stiffness is
  added to the stiffness built so far in `C` and copied to `Cmem`, and the stiffness without the
  Lade part is kept for the plastic return. In the plastic return the fixed point uses the elastic
  strain increment `inc_epe` with `C = C_no_lade + C_lade(sig)`.
- The flow-direction repetition applies only to the di Prisco plastic law. With Mohr-Coulomb, von
  Mises or Drucker-Prager the direction is taken from the elastic trial of the step.
- The fixed point stops when the squared change of the trial stress is at most `1e-24 * (size + 1)`
  of the squared stress size, or after 50 passes; the flow-direction repetition stops when the
  direction moves by at most `1e-13` or after 50 passes.

## Differences with the Professional version

- [Lade with a tension cut-off at a corner](../DIVERGENCES-PROFESSIONAL.md): with
  `group_materi_plasti_tension` at a corner (two or three principal stresses at the limit), both
  programs can end outside the admissible region; in the probe 15 of 40 paths exceeded the limit at
  the nodes or had a large nodal spread. This is a known limitation of the combination.
- [Lade elasticity with Mohr-Coulomb at an edge of the surface](../DIVERGENCES-PROFESSIONAL.md): at
  a surface edge this program returns to both planes, while the Professional takes a Lade stiffness
  that changes over the step. With one step the results differ (`sigxx = -194.890` here against
  `-185.546` there); with 40 and 400 steps both agree (`-132.517` and `-131.0479`). Both programs
  converge as the step is refined, so use small steps with Lade elasticity.

## See also

- [group_materi_plasti_diprisco_density](group_materi_plasti_diprisco_density.md)
- [group_materi_plasti_mohr_coul](group_materi_plasti_mohr_coul.md)
- [group_materi_plasti_tension](group_materi_plasti_tension.md)

## History

Earlier versions evaluated the Lade stiffness with the stress at the start of the step, which gave a
step-size-dependent answer; the end-of-step fixed point, the modulus of the stress after the plastic
return and the repeated flow direction for di Prisco plasticity were added afterwards.
