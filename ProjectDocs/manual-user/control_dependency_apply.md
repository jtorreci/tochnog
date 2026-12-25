# control_dependency_apply

Enables or disables the dependency lookup for the timesteps of one control index.

**Status:** complete

## Description

`control_dependency_apply` is the per-control-index switch of the dependency
machinery. `dependency_apply` is the global switch; a
`control_dependency_apply` record at the running control index overrides the
global value for that index. When the effective switch is `-no`,
`get_group_data()` reads the requested data record directly and skips every
`dependency_item` and `dependency_diagram` lookup. When the switch is `-yes`,
dependency diagrams modify the values as usual.

The switch and the highest `dependency_item` index are read once per assembly
in `get_group_data_step_values()` and frozen around the parallel element loop
by `get_group_data_freeze()`. Every integration point and element of one
assembly therefore uses the same switch value; a change between steps takes
effect at the next assembly.

This is useful when a model carries dependency tables but one phase must run
with the plain record values. The default is `-yes`: an index without a control
record inherits the global `dependency_apply` value, which itself defaults to
`-yes`. Any value other than `-no` leaves the dependency machinery enabled.

## Syntax

```
control_dependency_apply <index> <-yes|-no>
dependency_apply <-yes|-no>
```

`control_dependency_apply` is an `INTEGER` control record of length 1 with data
class `CONTROL`, indexed by the control index (`db_records.cc`). The global
`dependency_apply` is an `INTEGER` record of length 1, class `DEPENDENCY`, with
`no_index` set: it is stored at index 0 and applies to all indices unless a
control record overrides it. Neither record requires a companion at its index.

## Parameters

| Parameter | Meaning |
|---|---|
| `index` | Control index whose timesteps use this switch. |
| `-yes` | Keep the `dependency_item` / `dependency_diagram` lookup enabled. |
| `-no` | Skip the dependency lookup and return the data record values directly for this index. |
| absent | Inherit `dependency_apply`; if that record is also absent the switch is `-yes`. |
| `dependency_apply` | Global switch at index 0; the same `-yes` / `-no` values, default `-yes`. |

## Example

A single `-quad4` block is strained to 0.02 under uniaxial strain. A
`dependency_item` with `dependency_method -multiply` would reduce Young's
modulus from 1000 to 300 after t = 1, giving `sigxx` 6. With
`control_dependency_apply 0 -no` the dependency lookup is skipped at control
index 0, so the modulus stays 1000 and the target reports `sigxx` 20:

```tochnog
echo -no
number_of_space_dimensions 2
materi_velocity
materi_displacement
materi_stress
materi_strain_elasti
materi_strain_total
end_initia
node 1 0 0
node 2 1 0
node 3 0 1
node 4 1 1
element 1 -quad4 1 2 3 4
group_type 0 -materi
group_materi_memory 0 -total_linear
group_materi_elasti_young 0 1000.
group_materi_elasti_poisson 0 0.
dependency_item 1 -group_materi_elasti_young -all -time_current 2
dependency_diagram 1 0. 1. 1. 0.3
dependency_method 1 -multiply
control_dependency_apply 0 -no
geometry_line 1 0 0 0 1 0.01
geometry_line 2 1 0 1 1 0.01
geometry_line 3 0 0 1 0 0.01
bounda_dof 0 -geometry_line 1 -velx
bounda_dof 1 -geometry_line 3 -vely
bounda_dof 2 -geometry_line 2 -velx
bounda_time 2 0. 0.01 10. 0.01
control_timestep 0 2. 2.
target_item 0 -node_dof 4 -sigxx
target_value 0 20. 1.e-8
end_data
```

## Notes

- Implementation: metadata in `db_records_initialize()` (`db_records.cc`);
  the switch is read in `get_group_data_step_values()` and applied in
  `get_group_data()` (`group.cc`). `get_group_data_freeze()` (`group.cc`),
  called by `element_loop()` (`elem.cc`) around the parallel element loop, freezes the
  switch and highest dependency index for one assembly.
- `get_group_data_step_values()` initializes the effective switch to `-yes`,
  reads the global `dependency_apply`, then overwrites it with
  `control_dependency_apply` at the current control index when that record
  exists.
- When the dependency machinery is enabled, the code also accepts the
  groundflow pressure post-item names `-to_pres`, `-st_pres` and `-dy_pres` as
  dependency labels when `groundflow_pressure` is active; `get_group_data()`
  evaluates the pressure average over the element nodes for them.

## Differences with the Professional version

None known.

## See also

- [dependency_apply](dependency_apply.md)
- [dependency_item](dependency_item.md)
- [control_timestep](control_timestep.md)
