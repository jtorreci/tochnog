# group_materi_plasti_visco_power

Gives an element group a viscoplastic (rate-dependent) plasticity law with a power overstress rate.

**Status:** complete

## Description

`group_materi_plasti_visco_power` makes the plastic flow of an element
group depend on the loading rate. The record does not replace the plasticity
model of the group; it changes how fast that model is allowed to flow, so
that the stress may stay outside the yield surface for a while and creeps
back towards it.

The record is read in `set_stress()` (`stress.cc`) for every element of the
group. The plastic multiplier that the flow rule uses becomes

```
lambda = eta * (f / f_ref)^p
```

where `f` is the value of the yield function of the active plasticity model
(the overstress, positive outside the yield surface). The plastic strain rate
is `lambda` times the flow direction of the model, so the plastic strain of a
step is `lambda * dt` times that direction.

The record takes two or three values. With two values the reference stress
`f_ref` is 1, and the law reads `eta * f^p`. With three values the third one
is the reference stress, and the law reads `eta * (f/f_ref)^p`: the overstress
is then measured in units of the reference stress, which is what the GNU
manual of the version 3.0 describes. The reference stress must not be 0.

Below the yield surface the rate is 0, so a power law does not flow while
the material is inside the yield surface. The record
`group_materi_plasti_visco_always -yes` in the same group keeps the plain
power of the yield function, so that the law also flows for `f <= 0`. The
default is `-no`.

Use the record for the creep of soft soils and for other rate effects in
geomaterials, and to spread the localization of a plastic flow over time
instead of letting it collapse into one integration point. Unlike the
exponential law, the power law produces flow both in compression and in
tension, because its rate does not depend on the mean pressure.

The group needs a plasticity model of its own, `materi_stress` and
`materi_strain_plasti` in the initialization part, and a velocity
formulation. `materi_plasti_visco_apply -no` and
`control_materi_plasti_visco_apply -no` switch the record off.

## Syntax

```
group_materi_plasti_visco_power <index> <eta> <p>
group_materi_plasti_visco_power <index> <eta> <p> <f_ref>
```

## Parameters

| Parameter | Meaning |
|---|---|
| `index` | Element group index. The group must exist and be a material group. |
| `eta` | Fluidity constant of the law, in 1/(stress·time). Must be larger than 0. |
| `p` | Power of the overstress ratio. A power of 1 gives a rate that is linear in the overstress. |
| `f_ref` | Reference stress of the overstress ratio, in stress units. Optional; 1 when it is not given. Must not be 0. |

## Example

A one-dimensional bar in tension with a tension cut-off of 1 and a power
viscoplastic law:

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
group_materi_plasti_tension 0  1.
group_materi_plasti_visco_power 0 0.1 1.
control_timestep 0  0.5 0.5
control_timestep 1  1. 1.
target_item 0 -node_dof 1 -sigxx
target_value 0 2.666667 1.e-5
target_item 1 -node_dof 1 -eppxx
target_value 1 0.1666667 1.e-5
end_data
```

The stress of the bar is `sigxx` = 2.666667 and its plastic strain is
`eppxx` = 0.1666667 at the end of the second step. The stress stays above
the tension limit of 1, because the viscous law lets the overstress decay
over the viscous time scale instead of returning to the surface at once.

## Notes

- The law is integrated with a backward Euler step: the multiplier solves
  `lambda = eta * (f(lambda)/f_ref)^p` for the state at the end of the step.
  The bracket of that equation is closed around the trial state and the root
  is searched with an Illinois step.
- `group_materi_plasti_visco_power_name` and
  `group_materi_plasti_visco_power_value` give the parameters per plasticity
  model instead of per group; see
  [group_materi_plasti_visco_power_name](group_materi_plasti_visco_power_name.md).
- When both the plain record and the named records are given for a group,
  the plain record wins.

## Differences with the Professional version

- The step equation of the law is solved to convergence in the GNU for every
  step size, while the Professional does not converge it once the product of
  the stiffness, the fluidity and the step size grows beyond about 0.5: it
  returns the rate-independent state or overshoots the yield surface. The
  converged answers agree for small steps. See the `C183-VISCO-RETURN` row
  of [DIVERGENCES-PROFESSIONAL.md](../DIVERGENCES-PROFESSIONAL.md).
- The reference stress `f_ref` has no counterpart in the Professional, whose
  manual gives only the two values `eta` and `p`; the GNU manual of the
  version 3.0 gives the three-value form. With two values the GNU reads the
  same law as the Professional.
- The named form of the power law, `group_materi_plasti_visco_power_name`
  and `group_materi_plasti_visco_power_value`, exists in both programs; the
  differences in its value count and in a group with two plasticity models
  are on
  [group_materi_plasti_visco_power_name](group_materi_plasti_visco_power_name.md).

## See also

- [group_materi_plasti_visco_power_name](group_materi_plasti_visco_power_name.md)
- [group_materi_plasti_visco_exponential](group_materi_plasti_visco_exponential.md)
- [group_materi_plasti_tension](group_materi_plasti_tension.md)
- [materi_plasti_visco_apply](materi_plasti_visco_apply.md)
