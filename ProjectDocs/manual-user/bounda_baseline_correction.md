# bounda_baseline_correction

Corrects the baseline of a prescribed acceleration with a parabolic signal, to keep the velocity from drifting.

**Status:** complete

## Description

An acceleration prescribed over a long time interval integrates into a velocity that drifts away, because a small remaining offset in the acceleration accumulates in every time step. `bounda_baseline_correction` adds a second-order (parabolic) signal to the prescribed acceleration so that the velocity of the interval stays as close to zero as possible.

The interval and the correction apply to the acceleration dofs (`-accx`, `-accy`, `-accz`) of a `bounda_dof` record that takes its values from a `bounda_time` table, or from an SMC file read with `bounda_time_smc`. Other dofs of the same record (velocities, displacements) are not corrected.

The correction is `p(tau) = c0 + c1*tau + c2*tau^2` with `tau = (t - time_start)/(time_end - time_start)`, added to the prescribed acceleration inside the interval; outside the interval the acceleration is taken from the table as it is. The three coefficients come from a least-squares fit of the velocities of the time steps in the interval, starting from rest at `time_start`. The fitted coefficients are written to the database as `bounda_baseline_correction_parameters`, and a `bounda_baseline_correction_parameters` record given in the input is used instead of the fit.

## Syntax

```
bounda_baseline_correction <time_start> <time_end>
bounda_baseline_correction_parameters <index> <c0> <c1> <c2>
```

`bounda_baseline_correction` has no index: the two values are the start and the end of the interval, in the time units of the model. `bounda_baseline_correction_parameters` is optional; its `index` is the boundary index of the corrected `bounda_dof` record.

## Parameters

| Parameter | Meaning |
|---|---|
| `time_start` | Start of the corrected interval. |
| `time_end` | End of the corrected interval; must be larger than `time_start`. |
| `index` | Boundary index of the corrected `bounda_dof` record (`bounda_baseline_correction_parameters`). |
| `c0`, `c1`, `c2` | Coefficients of the parabola: the constant term, the term in `tau` and the term in `tau^2`. |

## Example

One `-truss` element with inertia, node 1 held and the acceleration of node 1 prescribed with `-accx` by the table 1 up to t = 2. The interval is [0, 1] with ten steps of 0.1. The fit gives `c0 = -1`, `c1 = 0`, `c2 = 0`: the acceleration in the interval becomes `1 - 1 = 0`, so the velocity stays 0 at t = 1.

```tochnog
echo -no
number_of_space_dimensions 1
materi_acceleration
materi_velocity
materi_displacement
end_initia
inertia_apply -yes
node 1 0
node 2 1
element 1 -truss 1 2
group_type 0 -truss
group_truss_area 0 1.
group_truss_elasti_young 0 1.
group_truss_density 0 2.
bounda_dof 10 1 -accx
bounda_time 10 0. 1. 0.5 1. 1. 1. 2. 0.
bounda_baseline_correction 0. 1.
control_timestep 10 0.1 1.
target_item 0 -bounda_baseline_correction_parameters 10 0
target_value 0 -1. 1.e-10
target_item 1 -node_dof 1 -velx
target_value 1 0. 1.e-10
end_data
```

Look at the two lines of the `.dbs` file: `bounda_baseline_correction_parameters  10  -1 0 -0` and `node_dof  1  0 0 0`, the velocity of node 1 remains 0 at t = 1.

## Output

`bounda_baseline_correction_parameters <index> <c0> <c1> <c2>` is written to the `.dbs` database when the coefficients are fitted. It can be read with a target and used in a later run as an input record.

## Notes

- `BOUNDA_BASELINE_CORRECTION` and `BOUNDA_BASELINE_CORRECTION_PARAMETERS` are defined in `db_records.cc`. `bounda_baseline_load()` fits or reads the coefficients, and `bounda()` applies them, both in `bounda.cc`.
- The fit runs once, at the first time step inside the interval, and is never repeated: the time step size of that first step fixes the step size of the fit, and a later change of the step size does not refit. The fit assumes the velocity is zero at `time_start`.
- The number of time steps follows from the time step size: the fit needs at least 3 steps in the interval. With fewer it stops with `Error: bounda_baseline_correction needs at least 3 time steps between time_start and time_end for bounda index : <index>`.
- Without a table, or with a load table that is given as values only (`bounda_time_increment`), the fit stops with `Error: bounda_baseline_correction needs a bounda_time table of time-value pairs for bounda index : <index>`. A `bounda_time_file` table is not a table for the fit either. With `bounda_time_smc` the whole SMC signal is used; see [bounda_time_smc](bounda_time_smc.md).
- A record with `time_end` not larger than `time_start` stops with an input error on `bounda_baseline_correction`.
- A `bounda_baseline_correction_parameters` record given in the input is used as it is; no fit is made and nothing is overwritten.
- The correction is added to every acceleration dof of the record. The sum of table load and correction is multiplied by the weighting factor of a geometry selection and by the linear or parabolic `bounda_factor` when one is active. It is used both for the acceleration dof and for the velocity bound that prescribes it. Other dofs of the same `bounda_dof` record keep the table value.

## Differences with the Professional version

- The interval and the fit: here the parabola is added to the prescribed acceleration at every time inside the interval, and the coefficients come from a least-squares fit of the velocities of the steps (`BASELINE-CORRECTION-SIGNAL`). The Professional adds the parabola to the points of the `bounda_time` table after `time_start` only, and its fit gives other coefficients on the same input.

## See also

- [bounda_dof](bounda_dof.md)
- [bounda_time_smc](bounda_time_smc.md)
- [materi_acceleration](materi_acceleration.md)
- [inertia_apply](inertia_apply.md)
