# control_bounda_relax

Database switch record for relaxing prescribed boundary conditions; accepted and
validated, but not read by the calculation.

**Status:** partial: the records are parsed and validated, yet no routine reads the switch value or the geometry record.

## Description

`control_bounda_relax <index> <-yes|-no>`, with the optional companion
`control_bounda_relax_geometry`, is accepted in the data part. The only
routine that looks at the records is `input_check_required()` (`input.cc`):
a `control_bounda_relax` record may not share its index with a
`control_timestep` record. In that case the run stops with

```
Error, CONTROL_BOUNDA_RELAX cannot be combined with CONTROL_TIMESTEP. Use another index.
```

Both records are registered in `db_records.cc` with the data class `CONTROL`,
`control_bounda_relax` with length 1 and `control_bounda_relax_geometry` with
length 2. No other source file reads either record, so the value of the switch
and the geometry have no effect on the calculation. A run gives the same
result with and without the records.

These records are accepted for input compatibility, but they do not relax a
prescribed boundary condition in this version. The example shows the actual
load path: the prescribed velocity ends through its `bounda_time` table, and
the later `bounda_force` value follows its own time table.

## Syntax

```
control_bounda_relax <index> <-yes|-no>
control_bounda_relax_geometry <index> <geometry_item> <geometry_index>
```

Both records are `INTEGER` and are optional. `index` is a control index of its
own; `control_bounda_relax_geometry` may only be present where a
`control_bounda_relax` record exists at the same index (`data_required` in
`db_records.cc`), unless `check_combination -no` suppresses that metadata check.

## Parameters

| Parameter | Meaning |
|---|---|
| `index` | Control index of the record; must not carry a `control_timestep` record. |
| `-yes` / `-no` | Switch value. Neither value changes the calculation; the value is not read. |
| `geometry_item`, `geometry_index` | Geometry entity and index of `control_bounda_relax_geometry`. Not read; any geometry entity is accepted. |

## Example

A bar with node 2 moved to x = 1 between t = 0 and t = 1 by a prescribed
velocity. From t = 1 the prescription is replaced by an external force that
falls from 1 to 0 between t = 1 and t = 2, with the two relax records present:

```tochnog
echo -no
number_of_space_dimensions 1
materi_velocity
materi_displacement
materi_strain_total
materi_stress
end_initia
node 1 0.
node 2 1.
element 1 -bar2 1 2
group_type 0 -materi
group_materi_elasti_young 0 1.
group_materi_elasti_poisson 0 0.
group_materi_memory 0 -total_linear
geometry_point 10 1. 1.e-3
bounda_dof 0 1 -velx
bounda_time 0 0. 0. 100. 0.
bounda_dof 1 2 -velx
bounda_time 1 0. 1. 1. 1.
bounda_force 2 2 -velx
bounda_time 2 1.00001 1. 2. 0.
control_timestep 10 0.1 1.0
control_bounda_relax 20 -yes
control_bounda_relax_geometry 20 -geometry_point 10
control_timestep 30 0.1 0.5
target_item 1 -node_dof 2 -disx
target_value 1 5.000050000500e-01 1.e-8
end_data
```

The target reports `disx` 0.5 at node 2 at t = 1.5, the same value the model
gives without the two relax records: the force follows the `bounda_force` and
`bounda_time` tables alone.

## Notes

- The index check runs for every record, also when the record is only present
  to be compatible with an input written elsewhere. Unlike the `data_required`
  metadata checks, the rejection of a shared `control_timestep` index remains
  active with `check_combination -no`.
- `control_bounda_relax` and `control_bounda_relax_geometry` form a family of
  their own: they carry an index that does not hold a `control_timestep`
  record.
- Removing a prescribed velocity is done by its `bounda_time` table, for
  example a table that ends at the time at which the force takes over.

## Differences with the Professional version

None known.

## See also

- [control_timestep](control_timestep.md)
- [bounda_dof](bounda_dof.md)
- [bounda_time_on_off](bounda_time_on_off.md)
