# control_plasti_apply

Enables or disables plastic constitutive updates for one control-timestep index.

**Status:** complete

## Description

Set this record to `-no` to obtain an elastic response during the timesteps associated with `index`.
Existing plastic strains and other history variables are retained; plastic flow resumes when a later control
index enables it. A control record overrides the global `plasti_apply` setting for that index. Other indices
continue to use the global setting, whose default is `-yes`.

The switch covers the yield-surface and direct-cutoff laws handled by the material stress update. Specialized
element constitutive laws can have their own switches.

## Syntax

```
control_plasti_apply index switch
```

## Parameters

| Parameter | Meaning |
|---|---|
| `index` | Integer index of the `control_timestep` records to which this switch applies. |
| `switch` | `-yes` applies the plastic laws; `-no` suppresses their stress and plastic-strain updates. Default: `-yes`. |

## Example

The truss has force limits of magnitude 0.5. Disabling plasticity for control index 10 leaves an elastic
force of 1 at the prescribed unit elongation.

```tochnog
echo -no
number_of_space_dimensions 1
materi_velocity
materi_displacement
end_initia
node 1 0
node 2 1
element 1 -truss 1 2
group_type 0 -truss
group_truss_area 0 1.
group_truss_elasti_young 0 1.
group_truss_plasti 0 -0.5 0.5
bounda_dof 1 1 -velx
bounda_dof 2 2 -velx
bounda_time 2 0. 1. 1. 1.
control_plasti_apply 10 -no
control_timestep 10 0.1 1.
target_item 1 -element_truss_force 1 0
target_value 1 1. 1.e-10
end_data
```

The target check reports the elastic truss force.

## Notes

The control registration is in `db_records.cc`. The global, per-control and per-group gates are combined in
`stress.cc` `set_stress()` through `materi_apply_gate_off()`; a group-level `-no` also disables plasticity for
that group.

## Differences with the Professional version

None known.

## See also

- [plasti_apply](plasti_apply.md)
- [group_plasti_apply](group_plasti_apply.md)
