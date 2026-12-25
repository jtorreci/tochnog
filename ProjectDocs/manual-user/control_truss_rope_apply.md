# control_truss_rope_apply

Per-timestep switch that turns the rope behaviour of truss groups on or off.

**Status:** complete

## Description

`control_truss_rope_apply` ignores the rope data of a truss group for the time steps of its control index: the group then carries compression like an ordinary truss.

A truss group with `group_truss_rope -yes` acts as a rope, so a compressive force is not carried and the force stays zero in compression. `control_truss_rope_apply index -no` switches that rope data off in the time steps with the same control index. It is convenient when a model is checked as a plain linear truss.

The global form of the record is [truss_rope_apply](truss_rope_apply.md).

`truss()` in `truss.cc` applies the switch. It limits the truss force in compression to zero only when the group has `group_truss_rope -yes` and the gate of `truss_rope_apply` / `control_truss_rope_apply` is not `-no`.

## Syntax

```
control_truss_rope_apply index switch
truss_rope_apply switch
```

`index` is the index of a `control_timestep` record. `switch` is `-yes` or `-no`.

`control_truss_rope_apply` is an INTEGER record of one value with an index and data class CONTROL; `truss_rope_apply` is an INTEGER record of one value without an index; see `db_records_initialize()` in `db_records.cc`.

## Parameters

| Parameter | Meaning |
|---|---|
| `index` | Control index of the time steps in which the switch applies. |
| `switch` | `-yes` (default) uses the rope data of `group_truss_rope`; `-no` ignores it, so the truss also carries compression. |

## Example

```tochnog
(
Tension-only truss with the rope switch off for the timesteps of index 10.
)
echo -no
number_of_space_dimensions 2
materi_velocity
materi_velocity_integrated
end_initia
node 1 0 0
node 2 1 0
element 1 -truss 1 2
group_type 0 -truss
group_truss_area 0 1.
group_truss_elasti_young 0 100.
bounda_dof 1 1 -velx -vely
bounda_dof 2 2 -velx
bounda_time 2 0. 0. 1. -0.1
bounda_dof 3 2 -vely
bounda_time 3 0. 0. 1. 0.
group_truss_rope 0 -yes
control_timestep 10 0.1 1.
control_truss_rope_apply 10 -no
end_data
```

Node 2 is moved towards node 1, so the rope is compressed. Look at `node_rhside` of node 2 in x: it is 5.5, the compressive force of a linear truss. With `control_truss_rope_apply 10 -yes` the rope drops the force to zero.

## Notes

- A `control_truss_rope_apply` record of the current time step overrules `truss_rope_apply`.
- `group_truss_rope` is an INTEGER record of one value for a truss group. It needs a truss dof: `materi_velocity_integrated` or `materi_displacement` (input check in `check.cc`).

## Differences with the Professional version

- The Professional accepts both records but keeps the rope: the compressive force stays zero. The GNU ignores the rope data, as the manual states for `-no`. Id: `ROPE-APPLY`, see [DIVERGENCES-PROFESSIONAL.md](../DIVERGENCES-PROFESSIONAL.md).

## See also

- [truss_rope_apply](truss_rope_apply.md)
