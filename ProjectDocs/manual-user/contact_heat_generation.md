# contact_heat_generation

Sets how much of the friction work of a slipping contact becomes heat.

**Status:** complete

## Description

`contact_heat_generation` gives the fraction of the frictional energy that is converted to heat in a sliding contact. In a step in which a contacter slides on a target, the friction force `Ff` acts at the slip velocity of the two sides; the heat contribution is

```text
Q = factor * Ff * slip_velocity
```

and it is added to the temperature equation of the contacter node. When the target is an analytic geometry of [contact_target_geometry](contact_target_geometry.md), the contacter receives the whole `Q`. When the target is an element of [contact_target_element_group](contact_target_element_group.md), the two sides share it: half goes to the contacter and half is distributed over the nodes of the target side, with the same weights as the contact forces.

The factor is read in `parallel_contact()` in `contact.cc`; its definition is `CONTACT_HEAT_GENERATION` in `db_records.cc`. The heat comes from friction, so the model needs a friction law (`contact_friction` or `contact_plasti_friction`), slip, and a temperature dof (`condif_temperature`).

## Syntax

```
contact_heat_generation <factor>
```

The record has no index (`no_index`), so the single value is the factor. The older GNU spelling `contact_heatgeneration` is accepted for the same factor; when both records are present the value of `contact_heat_generation` is used.

## Parameters

| Parameter | Meaning |
|---|---|
| `factor` | Fraction of the friction work that becomes heat. Default 0, no heat. |

There is no range check on the factor. A value between 0 and 1 is the physical range; values above 1 are accepted and scale the heat beyond the friction work.

## Example

A `-quad4` block pressed on a `geometry_line` floor by gravity and pulled along it at the velocity 0.5, with friction 0.5 and the heat factor 0.5. The model has a temperature dof.

```tochnog
echo -no
number_of_space_dimensions 2
materi_velocity
materi_displacement
materi_stress
condif_temperature
end_initia
inertia_apply -yes
node 1 0 1
node 2 1 1
node 3 1 2
node 4 0 2
element 1 -quad4 1 2 3 4
element_group 1 0
group_type 0 -materi -condif
group_materi_density 0 1
group_materi_elasti_poisson 0 0
group_materi_elasti_young 0 1000
group_materi_memory 0 -total_linear
group_condif_density 0 1
group_condif_capacity 0 1
group_condif_conductivity 0 0.1
force_gravity 0 -10
geometry_line 1 0 1 1 1 0.05
contact_target_geometry 0 -geometry_line 1
contact_penalty_velocity 100000
contact_friction 0.5
contact_heat_generation 0.5
bounda_dof 0 -ra 1 2 -ra -velx
bounda_time 0 0.5
options_mesh -fixed_in_space -fixed_in_space
options_stabilization -static
options_convection -no
control_timestep 0 0.01 0.05
end_data
```

The `.dbs` file shows `node_dof  1  0.5 -0.000630621177145 0.025 -6.93072507598e-05 0 -9.6260679269 0 1.18575414708 0 0 0.132457221578`: the last value is the temperature of the bottom node, 0.132457221578. The same input with `contact_heat_generation 0.` ends with a temperature of 0 and with `contact_heat_generation 1.` with 0.264914443789, twice the value: the factor scales the heat linearly.

## Output

The heat enters `node_rhside` in the slot of the temperature dof; after the solve the temperature is in the `-temp` slot of `node_dof`. The factor itself is written to the `.dbs` database as given.

## Notes

- Slip is needed for heat. With `contact_stick` at its default `-yes` the contact is in the stick state while the tangential nodal force is below half the friction limit; in the stick state no heat is produced, whatever the factor is.
- The friction limit is `contact_friction * normal_force`, or the Mohr-Coulomb limit of `contact_plasti_friction` when that record is present.
- The factor is read at every contact calculation, in every iteration of the step.
- The friction force is applied in both states (stick and slip); only the heat term is limited to slip.
- `check.cc` verifies that `materi_velocity` and `condif_temperature` are initialized for the legacy spelling `contact_heatgeneration`. The Professional spelling read here has no such check: without a temperature dof the factor is simply not used.

## Differences with the Professional version

No known differences in the value of the factor; the heat is `factor*Ff*slip_velocity` in both. The legacy GNU spelling `contact_heatgeneration` is still accepted here, while the Professional rejects the legacy spellings (row `DIALECT` in [DIVERGENCES-PROFESSIONAL.md](../DIVERGENCES-PROFESSIONAL.md)).

## See also

- [contact_apply](contact_apply.md)
- [contact_target_geometry](contact_target_geometry.md)
- [contact_target_element_group](contact_target_element_group.md)
