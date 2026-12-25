# materi_displacement_relative

Adds relative displacement dofs that start again from zero when the reference motion changes.

**Status:** complete

## Description

`materi_displacement_relative` is an initialization-part entry that adds a
relative displacement dof per space dimension to the `node_dof` records. The
dofs are named `disrx`, `disry` and `disrz`.

The relative displacement integrates the velocity in the same way as the
ordinary displacement, but it is set back to zero whenever the reference of
the motion moves:

- when a `control_timestep` record gives a time step different from the one
  before (the reference time step is kept in the record
  `materi_displacement_relative_ref`),
- when `control_reset_dof` resets a displacement dof.

The dof shows the displacement accumulated since the last change of stage,
which is useful after an excavation, a change of load increment or a reset of
the displacement.

## Syntax

```
materi_velocity
materi_velocity_integrated
materi_displacement
materi_displacement_relative
materi_strain_total
materi_stress
end_initia
```

The entry takes no values and no index. Three entries are required with it:
`materi_displacement` (which itself requires `materi_velocity`),
`materi_velocity` and `materi_velocity_integrated`. The input stops with an
error when one of them is missing.

## Parameters

| Parameter | Meaning |
|---|---|
| `materi_displacement_relative` | Adds the dofs `disrx`, `disry`, `disrz`: the displacement since the current reference. No values. |

## Example

```tochnog
echo -no
number_of_space_dimensions 1
materi_velocity
materi_velocity_integrated
materi_displacement
materi_displacement_relative
materi_strain_total
materi_stress
end_initia
node 1  0
node 2  1
element 1  -bar2 1 2
group_type 0  -materi
group_materi_elasti_young 0  2.0
group_materi_memory 0  -total_linear
bounda_dof 0  1 -velx
bounda_time 0  0.
bounda_dof 1  2 -velx
bounda_time 1  1.
control_timestep 0  0.5 0.5
control_timestep 1  1. 1.
target_item 0 -node_dof 2 -disrx
target_value 0 1. 1.e-5
target_item 1 -node_dof 2 -disx
target_value 1 1.5 1.e-5
end_data
```

The bar moves with a velocity of 1 in two `control_timestep` intervals, the
first with a time step of 0.5 and the second with a time step of 1. At the
start of the second interval the time step changes, so `disrx` is set to zero
there. At the end `disx` is 1.5 while `disrx` is 1: only the second interval.
Look at the `-disrx` and `-disx` targets of node 2.

## Notes

- The reference time step is stored in the record
  `materi_displacement_relative_ref` (one double, no index), which the
  database prints. A value given in the input is the initial reference: the
  dofs are then kept until a `control_timestep` interval uses a different
  time step.
- A reset with `control_reset_dof` on a displacement dof re-synchronizes the
  reference as well: the relative displacement of every node drops to zero at
  the step where the reset is applied, and it accumulates from there. The
  node selection filters of `control_reset_dof` do not restrict this reset.
- The time-step comparison uses the time step of the `control_timestep`
  record (the initial increment of the interval), not the sub-increments of
  the automatic time stepping.
- The three companion entries are separate dofs of their own type; the
  `node_dof` column order follows the initialization list.

## Differences with the Professional version

No known differences.

## See also

- [control_timestep](control_timestep.md)
- [control_reset_dof](control_reset_dof.md)
