# group_groundflow_consolidation_apply

Turns off the consolidation coupling for the elements of one element group.

**Status:** complete

## Description
Element-group switch for the consolidation term (the material divergence part of the groundflow equation). `-no` forces that term off for the elements of the group even when the coupling is enabled globally by `groundflow_consolidation_apply -yes` or for a step by `control_groundflow_consolidation_apply -yes`. `-yes` does not enable the coupling: activation comes only from the global or per-control switch, and with neither present the coupling stays off. The per-control record wins over the global record.

The input check requires the `groundflow_pressure` and `materi_velocity` unknowns, and `group_type` must exist at the same group index. When the record is absent the group follows the global and per-control switches. The legacy `group_groundflow_materidivergence -no` excludes a group in the same way, and `options_skip_groundflow_materidivergence -yes` removes the term for every group.

## Syntax
```
group_groundflow_consolidation_apply <element_group> <switch>
```
`<element_group>` is the element-group index. `<switch>` is `-yes` or `-no`.

## Parameters
| Parameter | Meaning |
|---|---|
| `element_group` | Element-group index; must have `group_type` at the same index. |
| `switch` | `-no` excludes the elements of this group from the consolidation term. `-yes` has no effect and cannot activate the term. The default when the record is absent is no group exclusion. |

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
group_groundflow_consolidation_apply 0 -no
inertia_apply -yes
mesh -fixed_in_space -fixed_in_space
control_timestep 0 1 1
options_processors 1
end_data
```
The global switch enables consolidation, but the group record excludes group 0, so the pressure equation runs without the material-divergence term.

## Notes
Registered in `db_records.cc` (`db_records_initialize()`) as an integer record of length one, class `GROUNDFLOW`, with `group_type` required at the same index. `groundfl.cc` `groundflow()` reads the global, control and group records. It treats a group value equal to `-no` as an exclusion and ignores a group value equal to `-yes`; only the control record (if present) or the global record supplies activation. The input check requires the `groundflow_pressure` and `materi_velocity` unknowns. See also [groundflow_consolidation_apply](groundflow_consolidation_apply.md) and [control_groundflow_consolidation_apply](control_groundflow_consolidation_apply.md).

## Differences with the Professional version
None known.

## History
Before the consolidation alignment, the global coupling defaulted to active; it now defaults to inactive as in the Professional, and this group record acts only as an exclusion.
