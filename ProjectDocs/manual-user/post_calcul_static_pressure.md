# post_calcul_static_pressure

Sets one static pressure for the whole domain in the groundflow post-processing.

**Status:** complete

## Description

`post_calcul_static_pressure value` replaces the static pressure that follows
from a phreatic level or from
[post_calcul_static_pressure_height](post_calcul_static_pressure_height.md) by
the constant `value` everywhere. It is useful when the static pressure of a
benchmark or of an analytical case is known as a number and not as a water
level.

The record holds one number and has no index. `calcul.cc` (`calcul_phreatic_coord()`)
replaces the static pressure that `groundflow_phreatic_coord()` in `groundfl.cc`
returns. It is used by:

- `post_calcul -groundflow_pressure -static_pressure`, the static pressure itself;
- `post_calcul -groundflow_pressure -dynamic_pressure`, the total pressure minus
  the static pressure;
- the dynamic pressure that `post_calcul -materi_stress -safety_piping` divides
  by.

The total pressure of `post_calcul -groundflow_pressure -total_pressure`, the
lifting factor `-safety_lifting` and the calculation itself are not changed. The
per-node overrides `node_static_pressure` and `node_dynamic_pressure` still take
precedence over the item values. The `value` is used as given; it is not capped
by `groundflow_pressure_atmospheric`.

## Syntax

```
post_calcul_static_pressure value
```

## Parameters

| Parameter | Meaning |
| --- | --- |
| `value` | Static pressure of the complete domain in post-processing, in the pressure unit of the model. |

## Example

The ground column of
[post_calcul_safety_default](post_calcul_safety_default.md) with a static
pressure of -7 for the complete domain:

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
post_calcul -groundflow_pressure -total_pressure -groundflow_pressure -static_pressure -groundflow_pressure -dynamic_pressure -materi_stress -safety_piping
post_calcul_static_pressure -7.
control_timestep 60 0.5 1.
target_item 0 -node_dof_calcul 1 -st_pres
target_value 0 -7. 1.e-6
target_item 1 -node_dof_calcul 1 -safety_piping
target_value 1 9.489583 1.e-4
end_data
```

The static pressure is -7 at every node, also above the phreatic level. At node
1 the total pressure -10 gives a dynamic pressure of -3, so the piping factor
becomes 9.489583; the targets check the static pressure and the piping factor.

## Notes

- The record does not change the phreatic level used by the calculation of the
  pore pressure; it only changes the values that `post_calcul` derives in
  post-processing.
- `-total_pressure` and `-safety_lifting` keep their values when the record is
  added, because they use the total pressure only.
- The record needs a groundflow analysis for the items that use the split:
  `groundflow_pressure` or a static phreatic level.

## Differences with the Professional version

- No known differences in the values that the split reports.
- `post_calcul -groundflow_pressure -dynamic_pressure` (and `-static_pressure`)
  without a phreatic level and without
  [post_calcul_static_pressure_height](post_calcul_static_pressure_height.md):
  the GNU reports the static pressure as 0 and the dynamic pressure as the total
  pressure, while the Professional stops with `Error, STATIC_PRESSURE cannot be
  calculated without a GROUNDFLOW_PHREATIC_LEVEL*. or
  POST_CALCUL_STATIC_PRESSURE_HEIGHT.` This is the row `PRES-DYNAMIC-NO-LEVEL`
  of [DIVERGENCES-PROFESSIONAL.md](../DIVERGENCES-PROFESSIONAL.md), a GNU
  extension.

## See also

- [post_calcul_static_pressure_height](post_calcul_static_pressure_height.md)
- [post_calcul_safety_method](post_calcul_safety_method.md)
- [post_calcul_safety_default](post_calcul_safety_default.md)
- [groundflow_phreatic_level](groundflow_phreatic_level.md)
- [groundflow_pressure_atmospheric](groundflow_pressure_atmospheric.md)

## History

The `pres` dof was aligned to the hydraulic head of the Professional in the K09
alignment of 2026-11-25; before, the GNU read the dof itself as the dynamic
pressure, so `-dynamic_pressure` reported what the `pres` dof held.
