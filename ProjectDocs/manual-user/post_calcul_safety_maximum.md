# post_calcul_safety_maximum

Caps the hydraulic safety factors that `post_calcul` computes with
`-safety_piping` and `-safety_lifting`.

**Status:** complete

## Description

`post_calcul_safety_maximum value` restricts the safety factors that
`post_calcul -materi_stress -safety_piping` and `-safety_lifting` report: a
computed factor above `value` is written as `value`. The record holds one
number, has no index, and is used together with
[post_calcul_safety_method](post_calcul_safety_method.md) and
[post_calcul_safety_default](post_calcul_safety_default.md).

The record is read in `calcul.cc` (`calculate_operat()`), which limits the factor
of every node and post point and of every value of a `-prival` or `-global` item.
Without the record there is no cap.

## Syntax

```
post_calcul_safety_maximum value
```

## Parameters

| Parameter | Meaning |
| --- | --- |
| `value` | Upper limit of a computed safety factor; default: no limit. |

## Example

The same ground column as in
[post_calcul_safety_default](post_calcul_safety_default.md), here with a maximum
of 4 instead of a default value:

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
post_calcul -materi_stress -safety_piping -materi_stress -safety_lifting
post_calcul_safety_maximum 4.
control_timestep 60 0.5 1.
target_item 0 -node_dof_calcul 1 -safety_piping
target_value 0 4. 1.e-6
target_item 1 -node_dof_calcul 1 -safety_lifting
target_value 1 3.546875 1.e-4
end_data
```

At node 1 the vertical stress is -25.46875, the dynamic pressure -7.5 and the
total pressure -10, so the piping factor would be 4.395833 and the lifting
factor 3.546875. The cap writes the piping factor as 4 and leaves the lifting
factor unchanged; the targets check both.

## Notes

- Only computed factors are capped. A point whose factor comes from
  [post_calcul_safety_default](post_calcul_safety_default.md) keeps that value,
  even when it lies above `value`.
- The record sets one limit for all nodes, post points and values of the item.
- The record needs a groundflow analysis: `-safety_piping` and `-safety_lifting`
  are calculated only when the pressure unknown `groundflow_pressure` is
  present.

## Differences with the Professional version

No known differences.

## See also

- [post_calcul_safety_method](post_calcul_safety_method.md)
- [post_calcul_safety_default](post_calcul_safety_default.md)
- [post_calcul_static_pressure](post_calcul_static_pressure.md)
