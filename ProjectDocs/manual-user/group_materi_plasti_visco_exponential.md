# group_materi_plasti_visco_exponential

Gives an element group a viscoplastic (rate-dependent) plasticity law with an exponential overstress rate.

**Status:** complete

## Description

`group_materi_plasti_visco_exponential` makes the plastic flow of an element
group depend on the loading rate. The record does not replace the plasticity
model of the group; it changes how fast that model is allowed to flow, so
that the stress may stay outside the yield surface for a while and creeps
back towards it.

The record is read in `set_stress()` (`stress.cc`) for every element of the
group. The plastic multiplier that the flow rule uses becomes

```
lambda = gamma * (-pressure) * exp(alpha * f)
```

where `f` is the value of the yield function of the active plasticity model
(the overstress, positive outside the yield surface) and `pressure` is the
mean stress `(sigxx + sigyy + sigzz)/3` of the integration point. The plastic
strain rate is `lambda` times the flow direction of the model, so the plastic
strain of a step is `lambda * dt` times that direction.

The rate is proportional to `-pressure`, so the law only produces flow under
compression, where the mean pressure is negative. A model loaded in tension
needs the power law (`group_materi_plasti_visco_power`) instead.

The argument of the exponential is capped by
`group_materi_plasti_visco_exponential_limit` (default 3), so the rate cannot
grow without bound.

Use the record for the creep of soft soils and for other rate effects in
geomaterials, and to spread the localization of a plastic flow over time
instead of letting it collapse into one integration point.

The group needs a plasticity model of its own, `materi_stress` and
`materi_strain_plasti` in the initialization part, and a velocity
formulation. `materi_plasti_visco_apply -no` and
`control_materi_plasti_visco_apply -no` switch the record off.

## Syntax

```
group_materi_plasti_visco_exponential <index> <gamma> <alpha>
```

## Parameters

| Parameter | Meaning |
|---|---|
| `index` | Element group index. The group must exist and be a material group. |
| `gamma` | Fluidity constant of the law, in 1/(stress·time). Must be larger than 0; a value of 0 or less stops the run with an error in `set_stress()`. |
| `alpha` | Coefficient of the exponent, in 1/stress. Must be larger than 0, for the same reason. |

## Example

A one-dimensional bar in compression with a von Mises yield stress of 1 and
an exponential viscoplastic law:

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
bounda_time 1  -1.
group_type 0  -materi
group_materi_elasti_young 0  2.0
group_materi_memory 0  -total_linear
group_materi_plasti_vonmises 0  1.
group_materi_plasti_visco_exponential 0 0.5 0.1
control_timestep 0  0.5 0.5
control_timestep 1  1. 1.
target_item 0 -node_dof 2 -eppxx
target_value 0 -0.192164 1.e-5
target_item 1 -node_dof 2 -sigxx
target_value 1 -2.61567 1.e-5
end_data
```

The plastic strain of the bar is `-eppxx` = -0.192164 and the stress is
`sigxx` = -2.61567 at the end of the second step. The stress is well outside
the yield surface of 1, because the exponential law lets the overstress
decay over the viscous time scale instead of returning to the surface at
once.

## Notes

- The exponent argument is capped at 3 by default. A larger value of
  `alpha*f` is clipped, so the rate saturates at
  `gamma * (-pressure) * exp(3)`.
- The law is integrated with a backward Euler step: the multiplier solves
  `lambda = rate(f(lambda))` for the state at the end of the step. The
  bracket of that equation is closed around the trial state and the root is
  searched with an Illinois step.
- `group_materi_plasti_visco_always -yes` in the same group keeps the plain
  power of the yield function, so that the law also flows below the yield
  surface. The default is `-no`, which restricts the flow to `f > 0`.

## Differences with the Professional version

- Very large steps with the exponent limit inactive: the GNU converges the
  rate equation of the step and its result does not depend on the iteration
  cap, while the Professional does not converge there and its answer moves
  with `materi_plasti_maximum_iterations`. Small steps agree. See the
  `C117-VISCO-EXPONENTIAL` row of
  [DIVERGENCES-PROFESSIONAL.md](../DIVERGENCES-PROFESSIONAL.md).
- The per-model form of the same law,
  `group_materi_plasti_visco_exponential_name` and
  `group_materi_plasti_visco_exponential_values`, is not accepted by the
  Professional; see the `VISCO-EXPONENTIAL-NAME` row of
  [DIVERGENCES-PROFESSIONAL.md](../DIVERGENCES-PROFESSIONAL.md) and
  [group_materi_plasti_visco_exponential_name](group_materi_plasti_visco_exponential_name.md).

## See also

- [group_materi_plasti_visco_exponential_name](group_materi_plasti_visco_exponential_name.md)
- [group_materi_plasti_visco_power](group_materi_plasti_visco_power.md)
- `group_materi_plasti_vonmises` (a plasticity model without a page of its own)
- [materi_plasti_visco_apply](materi_plasti_visco_apply.md)
