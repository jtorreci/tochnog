# group_materi_plasti_visco_exponential_name

Gives each plasticity model of an element group its own exponential viscoplastic parameters.

**Status:** complete

## Description

`group_materi_plasti_visco_exponential_name` lists the plasticity models of
an element group that must be evaluated with a rate-dependent law, and
`group_materi_plasti_visco_exponential_values` gives the parameters of that
law for each of the listed models, in the same order. The pair is the
per-model form of `group_materi_plasti_visco_exponential`: the plain record
gives one pair of parameters for the whole group, the named records give one
pair per model.

The records are read in `set_stress()` (`stress.cc`). When an integration
point yields, the code determines which plasticity model is active and looks
that model up in the list of names. A model that is named is evaluated with
its own exponential law, `lambda = gamma * (-pressure) * exp(alpha * f)`; a
model that is not named keeps the rate-independent behaviour. Use the named
form when only part of the plasticity of a group must be rate dependent, for
example a shear failure that creeps while a tension cut-off stays sharp.

The names are the record names of the plasticity models, written with a
leading dash: `-group_materi_plasti_vonmises`,
`-group_materi_plasti_tension`, `-group_materi_plasti_mohr_coul`. The
sub-surfaces of a model count for their parent record: the Drucker-Prager
apex counts for `-group_materi_plasti_druckprag`, the Matsuoka-Nakai apex
for `-group_materi_plasti_matsuokanakai` and the corners of the Mohr-Coulomb
model for `-group_materi_plasti_mohr_coul`.

`group_materi_plasti_visco_exponential_limit` in the same group caps the
argument `alpha*f` of the exponential; its default is 3.

The group needs a plasticity model of its own, `materi_stress` and
`materi_strain_plasti` in the initialization part, and a velocity
formulation. `materi_plasti_visco_apply -no` and
`control_materi_plasti_visco_apply -no` switch the named data off.

## Syntax

```
group_materi_plasti_visco_exponential_name <index> -<model_0> -<model_1> ...
group_materi_plasti_visco_exponential_values <index> <gamma_0> <alpha_0> <gamma_1> <alpha_1> ...
group_materi_plasti_visco_exponential_limit <index> <limit>
```

`group_materi_plasti_visco_exponential_value` (singular) is accepted as an
alias of `_values`.

## Parameters

| Parameter | Meaning |
|---|---|
| `index` | Element group index. The group must exist and be a material group. |
| `model_0 ...` | Names of the plasticity models of the group, each with a leading dash. |
| `gamma_0 ...` | Fluidity constant of the model, in 1/(stress·time). Must be larger than 0. |
| `alpha_0 ...` | Coefficient of the exponent of the model, in 1/stress. Must be larger than 0. |
| `limit` | Cap of the argument `alpha*f` of the exponential. Default 3. |

The number of values in `_values` must be exactly two per name. A different
number stops the run with the message that the record needs two values for
each name of the `_name` record. A `gamma` or an `alpha` of 0 or less stops
the run with an error in `set_stress()`.

## Example

A one-dimensional bar with a von Mises model that is made rate dependent:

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
group_materi_plasti_visco_exponential_name 0 -group_materi_plasti_vonmises
group_materi_plasti_visco_exponential_values 0 0.5 0.1
control_timestep 0  0.5 0.5
control_timestep 1  1. 1.
target_item 0 -node_dof 2 -eppxx
target_value 0 -0.192164 1.e-5
target_item 1 -node_dof 2 -sigxx
target_value 1 -2.61567 1.e-5
end_data
```

The named von Mises model gives the same result as the plain
`group_materi_plasti_visco_exponential 0 0.5 0.1` record: the plastic strain
is `-eppxx` = -0.192164 and the stress is `sigxx` = -2.61567.

## Differences with the Professional version

- The Professional reads `_name` as a single integer and refuses model names,
  so the named exponential data cannot be used there. The GNU follows the
  manual. See the `VISCO-EXPONENTIAL-NAME` row of
  [DIVERGENCES-PROFESSIONAL.md](../DIVERGENCES-PROFESSIONAL.md).
- The number of values in `_values` must be exactly two per name; the
  Professional runs with a missing value.

## See also

- [group_materi_plasti_visco_exponential](group_materi_plasti_visco_exponential.md)
- [group_materi_plasti_visco_power_name](group_materi_plasti_visco_power_name.md)
- [materi_plasti_visco_apply](materi_plasti_visco_apply.md)
