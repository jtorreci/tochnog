# groundflow_apply

Globally enables groundflow.

**Status:** complete

## Description
Globally enables groundflow. With `-no`, groundflow degrees of freedom are zeroed and groundflow records, selectors, and controls are removed before the calculation.

## Syntax
```
groundflow_apply <switch>
```

## Parameters
| Parameter | Meaning |
|---|---|
| `switch` | `-yes` keeps groundflow active and is the default. `-no` disables the groundflow calculation for the complete run. This record has no index. |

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
groundflow_apply -no
inertia_apply -yes
mesh -fixed_in_space -fixed_in_space
control_timestep 0 1 1
options_processors 1
end_data
```
Inspect `pres` and the groundflow velocity dofs; they remain zero even though pressure boundary data are present.

## Notes
This switch also removes groundflow entries from `bounda_dof`, `bounda_unknown`, and `control_reset_dof`. It is useful for obtaining a drained mechanical response without deleting the hydraulic input. The record is registered in `db_records.cc`; `general.cc` `groundflow_apply_transform()` performs the database transformation.

## Differences with the Professional version
None known.
