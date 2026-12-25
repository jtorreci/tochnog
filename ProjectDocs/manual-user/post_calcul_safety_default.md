# post_calcul_safety_default

Sets the safety factor that the hydraulic operators of `post_calcul` report when
the pressure in their denominator is zero.

**Status:** complete

## Description

`post_calcul_safety_default eps value` gives the safety factor of the points
where the pressure that `post_calcul -materi_stress -safety_piping` and
`-safety_lifting` divide by is (almost) zero. Above the phreatic level both the
total and the dynamic pressure are zero, so the quotient is undefined; with the
record those points report `value` instead of dividing by zero.

The record holds two numbers, `eps` and `value`, and has no index. It is read in
`calcul.cc` (`calculate_operat()`) and applied to every node and post point. When
the absolute value of the denominator pressure is smaller than `eps`, the factor
is `value`. Without the record `eps` is `TINY` (1.e-20 in `tochnog.h`) and
`value` is 0.

## Syntax

```
post_calcul_safety_default eps value
```

## Parameters

| Parameter | Meaning |
| --- | --- |
| `eps` | Pressure magnitude below which the factor is replaced; default 1.e-20. |
| `value` | Factor reported for those points; default 0. |

## Example

A column of ground with a phreatic level at 0.25, the pressure prescribed at the
bottom and the two hydraulic safety items:

```tochnog
echo -no
number_of_space_dimensions 2
groundflow_pressure
materi_velocity
materi_displacement
materi_stress
end_initia
node 1 0 0
node 2 1 0
node 3 0 1
node 4 1 1
element 1 -quad4 1 2 3 4
groundflow_phreatic_level 0.25
groundflow_density 1.
force_gravity 0. -10.
group_type 0 -materi -groundflow
group_materi_memory 0 -total_linear
group_materi_elasti_young 0 100.
group_materi_density_groundflow 0 2. 2.
group_groundflow_permeability 0 1.e-5 1.e-5
bounda_dof 10 1 -topres
bounda_time 10 -10.
bounda_dof 20 1 -velx -vely
bounda_time 20 0.
bounda_dof 30 3 -velx
bounda_time 30 0.
bounda_dof 40 2 -velx
bounda_time 40 0.
bounda_dof 50 4 -velx
bounda_time 50 0.
post_calcul -groundflow_pressure -total_pressure -groundflow_pressure -dynamic_pressure -materi_stress -safety_piping -materi_stress -safety_lifting
post_calcul_safety_default 1.e-3 99.
control_timestep 60 0.5 1.
target_item 0 -node_dof_calcul 1 -safety_piping
target_value 0 4.395833 1.e-4
target_item 1 -node_dof_calcul 3 -safety_lifting
target_value 1 99. 1.e-6
end_data
```

Node 1 is at the bottom, where the dynamic pressure is -7.5 and the vertical
stress -25.46875; the piping factor is 4.395833. Node 3 is above the phreatic
level, where both pressures are zero, so both factors are the default 99. The
targets check one value of each case.

## Notes

- The default value is not capped by
  [post_calcul_safety_maximum](post_calcul_safety_maximum.md); the cap applies to
  computed factors only.
- The record needs a groundflow analysis: `-safety_piping` and `-safety_lifting`
  are calculated only when the pressure unknown `groundflow_pressure` is
  present.
- The pressures and the stress of the factors are described in
  [post_calcul_safety_method](post_calcul_safety_method.md).

## Differences with the Professional version

No known differences.

## See also

- [post_calcul_safety_method](post_calcul_safety_method.md)
- [post_calcul_safety_maximum](post_calcul_safety_maximum.md)
- [post_calcul_static_pressure](post_calcul_static_pressure.md)
- [groundflow_phreatic_level](groundflow_phreatic_level.md)
