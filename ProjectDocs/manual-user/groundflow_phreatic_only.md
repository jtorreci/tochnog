# groundflow_phreatic_only

Restricts groundflow data to groups named by `groundflow_phreatic_level_multiple_element_group`.

**Status:** complete

## Description
Restricts groundflow data to groups named by `groundflow_phreatic_level_multiple_element_group`. Other groups lose `-groundflow` from `group_type` and have their `group_groundflow_*` records deleted.

## Syntax
```
groundflow_phreatic_only <switch>
```

## Parameters
| Parameter | Meaning |
|---|---|
| `switch` | `-yes` performs the database restriction. `-no` is the default and leaves all groups unchanged. This record has no index. |

## Example
```tochnog
echo -no
number_of_space_dimensions 2
materi_velocity
materi_displacement
materi_stress
groundflow_pressure
groundflow_velocity
end_initia
node 1 0 0
node 2 1 0
node 3 0 1
node 4 1 1
node 5 0 2
node 6 1 2
element 1 -quad4 1 2 3 4
element 2 -quad4 3 4 5 6
element_group 1 1
element_group 2 2
group_type 1 -materi -groundflow
group_type 2 -materi -groundflow
group_materi_elasti_young 1 1000
group_materi_elasti_young 2 1000
group_materi_memory 1 -total_linear
group_materi_memory 2 -total_linear
group_groundflow_permeability 1 0.1 0.1
group_groundflow_permeability 2 0.1 0.1
bounda_dof 0 -ra 1 2 3 4 5 6 -ra -velx -vely
bounda_time 0 0 0 1 0
bounda_dof 1 -ra 1 2 -ra -pres
bounda_time 1 0 -3 1 -3
force_gravity 0 -1
groundflow_density 1
groundflow_phreatic_level_multiple 0 1.5
groundflow_phreatic_level_multiple_element_group 0 1
groundflow_phreatic_only -yes
post_calcul -groundflow_pressure -total_pressure
control_timestep 0 1 1
options_processors 1
end_data
```
Group 1 retains groundflow because the multiple level names it. Group 2 becomes mechanical only.

## Notes
A group left with no type is an input error. The record is registered in `db_records.cc`; `groundfl.cc` `groundflow_phreatic_only_apply()` performs the edits after input and before calculation.

## Differences with the Professional version
A group that would lose its only type is an error in this program: the run stops with an error message that names the affected group and states that the group has only `-groundflow` and is not listed in `groundflow_phreatic_level_multiple_element_group` with `groundflow_phreatic_only -yes`. The Professional reports a more general `group_type` error instead. This difference is not listed in [the divergence index](../DIVERGENCES-PROFESSIONAL.md).
