# post_calcul_static_pressure_height

Defines height regions that give the static pore pressure of the groundflow pressure split.

**Status:** complete

## Description

`post_calcul_static_pressure_height` gives the static pore pressure of a node
from a reference height instead of a groundwater level. It is useful when the
static pressure of a model is known as a height, for example a ground surface
or a water table, and not as a phreatic level record.

A region is an interval of the vertical coordinate with its own reference
height. Inside a region the static pressure is

```
p_static = rho * g_vertical * (height_ref - z_vertical)
```

with `rho` from `groundflow_density`, `g_vertical` the vertical component of the
gravity vector and `z_vertical` the vertical coordinate of the node. The
pressure is zero at the reference height, negative (compression) below it and
positive above it.

The record is read by `groundflow_phreatic_coord()` in `groundfl.cc`, which is
the routine that answers every question for the static pressure:
`post_calcul -groundflow_pressure -static_pressure`, `post_calcul
-groundflow_pressure -dynamic_pressure`, and the dynamic pressure that
`post_calcul -materi_stress -safety_piping` divides by.

A phreatic level wins: a region is only used for a node to which no
[groundflow_phreatic_level](groundflow_phreatic_level.md) or
`groundflow_phreatic_level_multiple` record applies. The record is also only
read when the model has a pressure unknown (`groundflow_pressure` in the
initial section); in a mechanics-only static groundflow model it has no effect.

The region gives the static pressure only. The total pressure stays `pres -
rho * g_vertical * z_vertical`, taken from the `pres` degree of freedom, and the
dynamic pressure is the total pressure minus the static pressure.

## Syntax

```
post_calcul_static_pressure_height <coord_min> <coord_max> <height_ref> [...]
```

The values are region triples, as many as needed:

```
post_calcul_static_pressure_height 0. 4. 4.  4. 10. 10.
```

The example above defines two regions: one for vertical coordinates 0 to 4 with
reference height 4, and one for 4 to 10 with reference height 10.

## Parameters

| Parameter | Meaning |
| --- | --- |
| `coord_min` | Lower bound of the vertical coordinate of the region. |
| `coord_max` | Upper bound of the vertical coordinate of the region. |
| `height_ref` | Reference height of the region, in the length unit of the model; the static pressure is zero at this height. |

## Example

A 2D groundflow column with a pressure unknown, density 1 and gravity -10. No
phreatic level is given; one region covers the vertical coordinates 0 to 1 with
reference height 1:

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
post_calcul -groundflow_pressure -total_pressure -groundflow_pressure -static_pressure
post_calcul_static_pressure_height 0. 1. 1.
post_calcul_static_pressure_height_element_group -all
control_timestep 60 0.5 1.
target_item 0 -node_dof_calcul 1 -st_pres
target_value 0 -10. 1.e-6
end_data
```

Node 1 has vertical coordinate 0 and lies in the region, so its static pressure
is `1 * -10 * (1 - 0) = -10`. The target checks the item `-st_pres` of node 1.

## Notes

- The record has no index: one record holds all regions.
- The number of values must be a multiple of three; any other length is a data
  error for `post_calcul_static_pressure_height`.
- A node uses the first region that contains its vertical coordinate and whose
  group restriction allows it; regions that do not match are skipped.
- Both bounds are compared with a tolerance of `1.e-9` (`EPS_COORD` in
  `tochnog.h`), so a node on a bound belongs to the region.
- The vertical coordinate is the last space coordinate of the model: y in 2D and
  z in 3D.
- Without
  [post_calcul_static_pressure_height_element_group](post_calcul_static_pressure_height_element_group.md)
  every region applies to every node.
- A post point has no element, so it has no element group; at a post point only
  regions with `-all` apply.
- The static pressure is clipped by
  [groundflow_pressure_atmospheric](groundflow_pressure_atmospheric.md) (default
  0), so a positive static pressure above that value becomes the cap. A
  [post_calcul_static_pressure](post_calcul_static_pressure.md) record replaces
  the static pressure of the regions in post-processing.
- The total pressure is clipped by
  [groundflow_total_pressure_limit](groundflow_total_pressure_limit.md) and
  increased by `groundflow_addtopressure`; neither changes the static pressure.

## Differences with the Professional version

No known differences.

## See also

- [post_calcul_static_pressure_height_element_group](post_calcul_static_pressure_height_element_group.md)
- [post_calcul_static_pressure](post_calcul_static_pressure.md)
- [groundflow_phreatic_level](groundflow_phreatic_level.md)
- [groundflow_pressure_atmospheric](groundflow_pressure_atmospheric.md)
- [groundflow_total_pressure_limit](groundflow_total_pressure_limit.md)
