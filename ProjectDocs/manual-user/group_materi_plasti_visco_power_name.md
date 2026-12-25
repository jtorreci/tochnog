# group_materi_plasti_visco_power_name

Gives each plasticity model of an element group its own power viscoplastic parameters.

**Status:** complete

## Description

`group_materi_plasti_visco_power_name` lists the plasticity models of an
element group that must be evaluated with a rate-dependent law, and
`group_materi_plasti_visco_power_value` gives the parameters of that law
for each of the listed models, in the same order. The pair is the per-model
form of `group_materi_plasti_visco_power`: the plain record gives one pair
of parameters for the whole group, the named records give one pair per
model.

The records are read in `set_stress()` (`stress.cc`). When an integration
point yields, the code determines which plasticity model is active and looks
that model up in the list of names. A model that is named is evaluated with
its own power law, `lambda = eta * (f/f_ref)^p` with a reference stress of 1;
a model that is not named keeps the rate-independent behaviour. Use the
named form when only part of the plasticity of a group must be rate
dependent, for example a shear failure that creeps while a tension cut-off
stays sharp.

The names are the record names of the plasticity models, written with a
leading dash: `-group_materi_plasti_mohr_coul`,
`-group_materi_plasti_tension`, `-group_materi_plasti_vonmises`. The
sub-surfaces of a model count for their parent record: the Drucker-Prager
apex counts for `-group_materi_plasti_druckprag`, the Matsuoka-Nakai apex
for `-group_materi_plasti_matsuokanakai` and the corners of the Mohr-Coulomb
model for `-group_materi_plasti_mohr_coul`.

The group needs a plasticity model of its own, `materi_stress` and
`materi_strain_plasti` in the initialization part, and a velocity
formulation. `materi_plasti_visco_apply -no` and
`control_materi_plasti_visco_apply -no` switch the named data off.

## Syntax

```
group_materi_plasti_visco_power_name <index> -<model_0> -<model_1> ...
group_materi_plasti_visco_power_value <index> <eta_0> <p_0> <eta_1> <p_1> ...
```

## Parameters

| Parameter | Meaning |
|---|---|
| `index` | Element group index. The group must exist and be a material group. |
| `model_0 ...` | Names of the plasticity models of the group, each with a leading dash. |
| `eta_0 ...` | Fluidity constant of the model, in 1/(stress·time). Must be larger than 0. |
| `p_0 ...` | Power of the overstress ratio of the model. |

The number of values in `_value` must be exactly two per name. A different
number stops the run with a message that the record needs two values for
each name of the `_name` record.

## Example

A one-dimensional bar in tension whose tension cut-off is made rate
dependent:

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
group_materi_plasti_visco_power_name 0 -group_materi_plasti_tension
group_materi_plasti_visco_power_value 0 0.1 1.
control_timestep 0  0.5 0.5
control_timestep 1  1. 1.
target_item 0 -node_dof 1 -sigxx
target_value 0 2.666667 1.e-5
target_item 1 -node_dof 1 -eppxx
target_value 1 0.1666667 1.e-5
end_data
```

The stress of the bar is `sigxx` = 2.666667 and its plastic strain is
`eppxx` = 0.1666667 at the end of the second step, the same result as the
plain `group_materi_plasti_visco_power 0 0.1 1.` record.

## Notes

- When the plain `group_materi_plasti_visco_power` record and the named
  records are both given for a group, the plain record wins and the names
  are ignored, as in the Professional.
- The named form of the exponential law is
  `group_materi_plasti_visco_exponential_name` with
  `group_materi_plasti_visco_exponential_values`; see
  [group_materi_plasti_visco_exponential_name](group_materi_plasti_visco_exponential_name.md).

## Differences with the Professional version

- The number of values in `_value` must be exactly two per name. The
  Professional runs with a missing value. See the
  `VISCO-POWER-VALUE-COUNT` row of
  [DIVERGENCES-PROFESSIONAL.md](../DIVERGENCES-PROFESSIONAL.md).
- A group with two plasticity models and a viscoplastic law is not
  evaluated the same way: the GNU returns along the most violated surface
  and leaves the other one inactive, while the Professional applies the
  viscous law to the tension model alone. The two programs agree for a
  group with a single model. See the `C116-VISCO-MULTI-SURFACE` row of
  [DIVERGENCES-PROFESSIONAL.md](../DIVERGENCES-PROFESSIONAL.md).

## See also

- [group_materi_plasti_visco_power](group_materi_plasti_visco_power.md)
- [group_materi_plasti_visco_exponential_name](group_materi_plasti_visco_exponential_name.md)
- [materi_plasti_visco_apply](materi_plasti_visco_apply.md)
