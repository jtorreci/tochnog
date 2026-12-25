# bounda_time_until_force

Lowers a prescribed value while the reaction force of its node is above a limit.

**Status:** GNU extension

## Description

`bounda_time_until_force` limits the reaction of a node whose velocity, displacement or other unknown is prescribed. It reads the reaction of the node in the previous time step. When the magnitude of that reaction is above `max_force`, the value prescribed in the current step is multiplied by

```text
factor * ( max_force / reaction )
```

With a factor below 1 the prescribed value is reduced in steps until the reaction falls back under the limit. This keeps a displacement- or velocity-controlled load under a force limit without changing the formulation to `bounda_force`.

The record is read in `bounda()` in `bounda.cc`; its definition is `BOUNDA_TIME_UNTIL_FORCE` in `db_records.cc`. The reaction comes from `node_rhside_previous`, which `top.cc` fills at the end of every step.

## Syntax

```
bounda_time_until_force <index> <max_force> <factor>
```

`index` is the boundary index of the `bounda_unknown` / `bounda_dof` record whose value is limited. The combination check in `input_check_required()` (`input.cc`) stops the run when no `bounda_time` record exists at that index; `check_combination -no` switches that check off. A `factor` that is not positive, or greater than 1, stops the run with `Error detected for data item : bounda_time_until_force` and the boundary index.

## Parameters

| Parameter | Meaning |
|---|---|
| `index` | Boundary index of the record whose prescribed value is reduced. |
| `max_force` | Reaction magnitude above which the prescribed value is lowered. |
| `factor` | Fraction of the correction that is applied, `0 < factor <= 1`. |

## Example

A bar fixed at node 1 and pulled at node 2 with the velocity 0.1. The reaction of node 2 grows at every step; with the limit 1.5 it is reduced at the third step.

```tochnog
echo -no
number_of_space_dimensions 1
materi_velocity
materi_displacement
materi_stress
end_initia
node 1 0.
node 2 1.
element 1 -bar2 1 2
group_type 0 -materi
group_materi_elasti_young 0 100.
group_materi_elasti_poisson 0 0.
group_materi_memory 0 -total_linear
bounda_dof 0 1 -velx
bounda_time 0 0.
bounda_unknown 1 2 -velx
bounda_time 1 0.1
bounda_time_until_force 1 1.5 0.5
control_timestep 0 0.1 0.3
end_data
```

The first two steps prescribe the full velocity 0.1 and the reaction of node 2 reaches 2.0. In the third step the reaction is above the limit, so the velocity becomes `0.1*0.5*(1.5/2.0) = 0.0375`. The `.dbs` file shows `node_dof  2  0.0375 0.02375 2.375 0 0 0 0 0` and `node_rhside_previous  2  -2.375 0 2.375 0 0 0 0 0`.

## Output

`node_rhside_previous` of each node holds a copy of `node_rhside` of the previous step, with one value per principal unknown. It is written at the end of every step, also when the record is not used.

## Notes

- The record acts on prescribed values only, that is on `bounda_unknown` and [bounda_dof](bounda_dof.md). It has no effect on a nodal force of `bounda_force`.
- The reaction is read from the slot of the velocity dof, `(NODE_RHSIDE_PREVIOUS, node)[velocity slot]`, and its absolute value is compared with `max_force`. The comparison is strict: a reaction equal to the limit leaves the prescribed value unchanged.
- There is no lower limit on the reduction. With a small `factor` the prescribed value is scaled by `factor*max_force/reaction` as a whole, not by the excess over the limit, so the reaction can fall well below `max_force` in one step.
- The limit is applied after the load has been read from `bounda_time` and after the spatial factors of [bounda_factor](bounda_factor.md), so it scales the value that would otherwise be prescribed.
- The record `node_rhside` is reset at the start of every equilibrium iteration; the stored previous value is the one of the last iteration of the step.
- `node_rhside_previous` is also written for models that do not use this record.

## Differences with the Professional version

No known differences. The record is not listed in the Professional manual and it has no row in the divergence table; no behaviour of the Professional binary was measured for it.

## See also

- [bounda_time_until_data](bounda_time_until_data.md)
- [bounda_dof](bounda_dof.md)
- [bounda_factor](bounda_factor.md)
- [control_timestep](control_timestep.md)
