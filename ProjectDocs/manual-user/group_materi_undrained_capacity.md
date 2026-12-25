# group_materi_undrained_capacity

Gives an element group the storage capacity of an undrained groundwater analysis.

**Status:** complete

## Description

`group_materi_undrained_capacity` is the storage capacity `C` of an
undrained groundwater analysis of a soil. The record replaces the
groundwater pressure dof of the group by a pressure that the program
computes from the volumetric strain rate of the element, so that the
displacement equations can be solved without the large and ill-conditioned
coupled soil-groundwater matrix.

The record is read in `materi()` (`materi.cc`) for every element of the
group. Per step and per integration point the excessive undrained pressure
is accumulated as

```
p_u += d(eps_vol) / C
```

where `eps_vol` is the trace of the strain increment (negative in
compression). The pressure acts isotropically on the skeleton: the total
stress that the momentum equilibrium uses is the effective constitutive
stress plus `(p_fixed + p_u) * I`, where `p_fixed` is the total pressure of
the hydraulic heads when the group has a groundwater pressure field.

The stress dofs keep the effective value, so the undrained response is the
drained response plus the volumetric stiffness `1/C`. For an isotropic
linear soil the undrained bulk modulus is therefore the drained bulk
modulus plus `1/C`.

Use the record for an undrained (u-p) soil analysis in which the pore
pressure response is wanted without solving the coupled system.

The capacity must be larger than 0, and the group needs `materi_stress` in
the initialization part. The record
`control_materi_undrained_apply <index> -no` switches the undrained
analysis off for the time steps of that control index; the default is
`-yes`.

## Syntax

```
group_materi_undrained_capacity <index> <C>
```

## Parameters

| Parameter | Meaning |
|---|---|
| `index` | Element group index. The group must exist and be a material group. |
| `C` | Storage capacity of the soil, in pressure per relative volume change. Must be larger than 0. |

## Example

A one-dimensional bar of a soil with a stiffness of 3 and a capacity of 1,
loaded with a unit compressive force:

```tochnog
echo -no
number_of_space_dimensions 1
materi_velocity
materi_displacement
materi_strain_total
materi_stress
end_initia
node 1 0.
node 2 1.
element 1 -bar2 1 2
bounda_dof 0 1 -velx
bounda_time 0 0.
bounda_force 1 2 -velx
bounda_time 1 -1.0
group_type 0 -materi
group_materi_memory 0 -total_linear
group_materi_elasti_young 0 3.
group_materi_undrained_capacity 0 1.0
control_timestep 0 1. 1.
target_item 0 -node_dof 1 -sigxx
target_value 0 -0.75 1.e-8
end_data
```

The axial stress of the bar is `sigxx` = -0.75. The drained response
`E * eps` and the excessive pressure `eps / C` share the applied force, so
the strain is -0.25 and the stress is `3 * -0.25 = -0.75`, while the
undrained pressure is -0.25.

## Output

The pressure of every integration point is stored in
`element_intpnt_materi_undrained_pressure`, one value per integration
point, with the mean of the element in
`element_intpnt_materi_undrained_pressure_average`.

## Differences with the Professional version

No known differences. The undrained analysis of the GNU follows the manual
of the Professional: the capacity is read per element group, the excessive
pressure is accumulated per integration point, and the stress dofs keep the
effective value.

## See also

- [groundflow_consolidation_apply](groundflow_consolidation_apply.md)
- [group_materi_memory_total_linear](group_materi_memory_total_linear.md)
