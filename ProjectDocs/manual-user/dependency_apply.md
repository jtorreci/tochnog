# dependency_apply

Global switch of the `dependency_item` machinery.

**Status:** complete

## Description

`dependency_apply` switches the dependency records `dependency_item` and `dependency_diagram` and their modifiers on or off. With `-yes` the dependencies are applied; with `-no` the records are ignored and the `group_*` records keep their input values. The default is `-yes`.

`get_group_data()` in `group.cc` reads the switch through `get_group_data_step_values()`. When the switch is `-no`, `get_group_data()` returns the group record directly, as a plain database lookup.

The per-timestep form is `control_dependency_apply index switch`; it overrides the global record for the time steps of its control index.

## Syntax

```
dependency_apply switch
control_dependency_apply index switch
```

`switch` is `-yes` or `-no`.

`dependency_apply` is an INTEGER record of one value, data class DEPENDENCY, without an index; `control_dependency_apply` is an INTEGER record of one value with an index and data class CONTROL; see `db_records_initialize()` in `db_records.cc`.

## Parameters

| Parameter | Meaning |
|---|---|
| `switch` | `-yes` (default) applies the dependencies; `-no` ignores them. |
| `index` | Control index of the time steps (control form only). |

## Example

```tochnog
(
A Young's modulus diagram is switched off by dependency_apply -no.
)
echo -no
number_of_space_dimensions 2
materi_velocity
materi_displacement
materi_stress
materi_strain_elasti
end_initia
node 1 0 0
node 2 1 0
node 3 0 1
node 4 1 1
element 1 -quad4 1 2 3 4
group_type 0 -materi
group_materi_memory 0 -total_linear
group_materi_elasti_young 0 1000.
group_materi_elasti_poisson 0 0.3
geometry_line 1 0 0 0 1 0.01
geometry_line 3 0 1 1 1 0.01
bounda_dof 0 -geometry_line 1 -velx -vely
bounda_dof 1 -geometry_line 3 -vely
bounda_time 1 0. 0. 1. -0.01
dependency_item 1 -group_materi_elasti_young 0 -time_current 2
dependency_diagram 1 0. 1. 1. 3.
dependency_apply -no
control_timestep 0 1. 1.
end_data
```

The Young's modulus of group 0 has a diagram that would replace it by 3 at t = 1, because the default `dependency_method` is `-use`, but `dependency_apply -no` leaves the value 1000.

## Notes

- The switch is read once per element assembly step and reused for every integration point of that step; see `get_group_data_freeze()` in `group.cc`.
- `linear_calculation_apply -yes` deletes the `dependency_item` and `dependency_diagram` records that make a `group_*` record depend on a dof; a dependency on `-time_current` is kept. See [linear_calculation_apply](linear_calculation_apply.md).

## Differences with the Professional version

No known differences.

## See also

- [control_dependency_apply](control_dependency_apply.md)
- [dependency_item](dependency_item.md)
