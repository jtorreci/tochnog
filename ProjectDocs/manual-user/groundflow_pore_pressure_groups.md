# groundflow_pore_pressure_groups

Explains which element groups transfer pore pressure to the material skeleton.

**Status:** complete

## Description
Explains which element groups transfer pore pressure to the material skeleton. This is a behavior page; there is no `groundflow_pore_pressure_groups` input record.

## Syntax
```
group_type <group> -materi -groundflow
group_type <group> -materi
```

## Parameters
| Parameter | Meaning |
|---|---|
| `group` | Integer element-group index. |
| `-materi -groundflow` | Adds the calculated pore pressure to the material stress and, for an interface, to its facing nodes. |
| `-materi` | Uses effective material stress without adding groundflow pressure. |

## Example
```tochnog
echo -no
number_of_space_dimensions 2
materi_velocity
materi_stress
groundflow_velocity
groundflow_pressure
end_initia
node 1 0 0
node 2 1 0
node 3 0 1
node 4 1 1
element 1 -quad4 1 2 3 4
group_type 0 -groundflow -materi
group_groundflow_capacity 0 1
group_groundflow_permeability 0 0.1 0.1
group_materi_elasti_young 0 1
group_materi_memory 0 -updated_linear
bounda_dof 0 -ra 1 3 -ra -velx
bounda_dof 1 -ra 2 4 -ra -velx
bounda_dof 2 -ra 1 2 3 4 -ra -vely
bounda_dof 3 -ra 1 2 -ra -pres
bounda_time 0 0 -1 1 -1
bounda_time 1 0 1 1 1
bounda_time 2 0 0 1 0
bounda_time 3 0 0 1 0
groundflow_consolidation_apply -yes
groundflow_total_pressure_limit 1.e10
inertia_apply -yes
mesh -fixed_in_space -fixed_in_space
control_timestep 0 1 1
options_processors 1
end_data
```
The single group has both types, so its mechanical stress includes the groundflow pressure contribution.

## Notes
The pressure contribution uses `p_total = pres - rho*g_vert*z`, interpolated from nodal values, multiplied by `groundflow_pressure_factor` and the group filling factor. Interface groups require both `-materi` and `-groundflow` for face pressure. `materi.cc` `materi_pore_pressure_nodal()` and the material stress assembly implement the rule; `interface.cc` handles interface faces.

## Differences with the Professional version
[GF-GROUP-NO-DATA](../DIVERGENCES-PROFESSIONAL.md) records that GNU Tochnog accepts a `-groundflow` group without `group_groundflow_*` data, while the Professional stops.
