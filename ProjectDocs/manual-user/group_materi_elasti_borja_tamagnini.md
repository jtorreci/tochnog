# group_materi_elasti_borja_tamagnini

Nonlinear hyperelastic law of Borja and Tamagnini for Cam-Clay-type soils.

**Status:** complete

## Description

`group_materi_elasti_borja_tamagnini` defines the elastic response of a material group with the
hyperelastic law of Borja and Tamagnini (1998, "Cam-Clay plasticity, part III", Comput. Methods
Appl. Mech. Engrg. 155, equations 3.4-3.12). The bulk response stiffens exponentially with the
elastic volumetric compression and the shear modulus grows with that compression. The law can be
combined with a plasticity model; it acts on the elastic strain.

With `e` the elastic strain tensor, `eps_v = trace(e)`, `eps_s^2 = (2/3) dev(e):dev(e)` and
`Omega = -eps_v/khat`, the stress and the shear modulus are

```
p     = -pr * exp(Omega) * (1 + (3/2) * alpha * eps_s^2 / khat)
mu    = G0 + alpha * pr * exp(Omega)
sigma = p I + 2 mu dev(e)
```

At zero elastic strain the stress is `-pr I`. The law is evaluated for the old and the new elastic
strain and, under the incremental formulation, the difference is added to the stress. Initialize the
stress at `-pr I` (for example with [control_reset_dof](control_reset_dof.md)) when the absolute
stress of the paper is wanted. In a 2D plane-strain model the out-of-plane elastic strain is zero,
which still enters `eps_v` and the deviatoric part.

## Syntax

```
group_materi_elasti_borja_tamagnini index G0 alpha khat pr
```

One record per element group, with four floating-point values on the same record. `khat` must be
positive; otherwise the run stops with `Error: khat in group_materi_elasti_borja_tamagnini should be
larger than 0.`

## Parameters

| Parameter | Meaning |
|---|---|
| `index` | Integer element-group index. |
| `G0` | Shear modulus at zero volumetric compression. |
| `alpha` | Coupling factor of the shear modulus and of the pressure term. |
| `khat` | Elastic compressibility, larger than zero. |
| `pr` | Reference pressure; the stress at zero elastic strain is `-pr` on the diagonal. |

## Example

A plane-strain square is compressed in both in-plane directions by 0.01 in ten steps, from zero
initial stress. The final `sigxx` is the stress increment of the law, `-64.5572`.

```tochnog
echo -no
number_of_space_dimensions 2
materi_velocity
materi_stress
materi_strain_total
materi_strain_elasti
end_initia
bounda_time 0 0 0 100 0
bounda_time 1 0 -0.02 100 -0.02
bounda_time 2 0 0 100 0
bounda_time 3 0 -0.02 100 -0.02
bounda_unknown 0 -ra 1 3 -ra -velx
bounda_unknown 1 -ra 2 4 -ra -velx
bounda_unknown 2 -ra 1 2 -ra -vely
bounda_unknown 3 -ra 3 4 -ra -vely
control_timestep 0 0.05 0.5
element 1 -quad4 1 2 3 4
group_type 0 -materi
group_materi_memory 0 -updated_without_rotation
group_materi_elasti_borja_tamagnini 0 100. 0. 0.01 10.
node 1 0 0
node 2 1 0
node 3 0 1
node 4 1 1
post_point 1 0.5 0.5
target_item 1 -post_point_dof 1 -sigxx
target_value 1 -64.5572 1.e-4
end_data
```

## Notes

- `db_records.cc` `db_records_initialize()` defines the four-value record. `check.cc` `check()`
  requires `materi_stress` and `materi_strain_elasti`.
- `hyperela.cc` `hyperelasticity()` computes the stress and its analytic tangent `Chyper` from the
  elastic strain. `stress.cc` `set_stress()` calls it for the old and the new elastic strain, adds the
  difference to the stress increment and the tangent to the material matrix. The tangent is always
  analytic; `group_materi_hyper_stiffness` has no effect on this law.
- The implementation uses small-strain invariants. The logarithmic principal stretches of the paper
  coincide with them at small strain.

## Differences with the Professional version

- [Borja and Tamagnini hyperelasticity](../DIVERGENCES-PROFESSIONAL.md): this program follows the law
  of the paper, so the result does not depend on the step size (isotropic compression `eps_v = -0.03`
  from zero stress gives `-190.855` for 1, 4 and 20 steps, and the pure-shear modulus is
  `G0 + alpha pr`). The Professional implements an incremental, step-dependent law with a different
  shear modulus; the same compression gives `-30`, `-53.54` and `-69.24` with 1, 4 and 20 steps.

## See also

- [control_reset_dof](control_reset_dof.md)
- [group_materi_elasti_young_power](group_materi_elasti_young_power.md)
