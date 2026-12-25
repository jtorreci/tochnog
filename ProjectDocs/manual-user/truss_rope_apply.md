# truss_rope_apply

Global switch that applies or ignores the rope data of the truss element groups.

**Status:** complete

## Description

`group_truss_rope <group> -yes` turns the trusses of an element group into ropes: a rope cannot carry compression, so a negative (compressive) truss force is set to 0. `truss_rope_apply` is a global switch for that behaviour, and [control_truss_rope_apply](control_truss_rope_apply.md) is its per-timestep form. With `-no` the rope data of `group_truss_rope` is ignored and the trusses of the group carry compression like ordinary trusses; with `-yes`, the default, the rope data is applied.

Use the switch to run an input with the rope data off, for example to compare a rope with a bar or to calculate a model "just linear" without editing the group records.

The switch is read in `truss()` in `truss.cc`, which assembles `-truss` elements and the axial part of `-trussbeam` elements. It changes the rope clamp only; the elastic properties, the plasticity limits and the other truss records are not affected.

## Syntax

```
truss_rope_apply <switch>
control_truss_rope_apply <index> <switch>
```

`truss_rope_apply` is the global form and takes no index: the `TRUSS_ROPE_APPLY` record of `db_records.cc`, an integer record of length 1 of the control class with `no_index = 1`. `control_truss_rope_apply` is the indexed form: the `CONTROL_TRUSS_ROPE_APPLY` record, an integer record of length 1 of the control class, indexed by the control index `<index>`, the index of the `control_timestep` record of the timestep.

Both records are read by `materi_apply_gate_off()` in `general.cc`. It reads the global record, then the control record at the index of the current timestep (the current `ICONTROL`), and only the value `-no` switches the rope data off. The control record at the current index overrules the global record; without a control record at that index the global record applies; with neither record the default is `-yes`.

## Parameters

| Parameter | Meaning |
|---|---|
| `switch` | `-yes` (default): apply the rope data of `group_truss_rope`. `-no`: ignore the rope data, so the trusses carry compression. |
| `index` | (`control_truss_rope_apply`) Control index of a `control_timestep` record; the switch applies to the timesteps of that index. |

## Example

A unit truss of length 1, area 1 and Young's modulus 100, compressed by 0.1. The group has the rope data, and `truss_rope_apply -no` switches it off:

```tochnog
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
group_truss_rope 0 -yes
bounda_dof 1 1 -velx -vely
bounda_dof 2 2 -velx
bounda_time 2 0. 0. 1. -0.1
bounda_dof 3 2 -vely
bounda_time 3 0. 0. 1. 0.
truss_rope_apply -no
control_timestep 10 0.1 1.
target_item 0 -node_rhside 2 -velx
target_value 0 5.5 1.e-6
end_data
```

With the rope data ignored, the compressed truss carries a compressive force of -5.5 and pushes node 2 with 5.5; the target checks that reaction, and the output database `<input>.dbs` holds `element_truss_force 1 -5.5`. With `truss_rope_apply -yes`, or without the record, the rope clamps the force to 0 and the same reaction is 0.

## Notes

- The rope clamp in `truss()` sets a negative truss force to 0 when the element group has `group_truss_rope -yes`. The truss force is positive in tension, so compression is the negative branch that the clamp removes.
- `group_truss_rope` is a record of the `TRUSS` class with one value per element group; it is `-no` unless the group sets it to `-yes`. The switch has no effect on a group without `group_truss_rope -yes`.
- The switch only gates the rope clamp; the plasticity limits of the group are gated separately by `plasti_apply` and `control_plasti_apply`. The truss memory is a group record; see [group_truss_memory](group_truss_memory.md).

## Differences with the Professional version

- The Professional accepts both records but keeps the rope data with `-no`: a compressed rope truss still carries force 0. This program follows the manual and ignores the rope data with `-no`, so the truss carries compression (row `ROPE-APPLY` in `DIVERGENCES-PROFESSIONAL.md`).

## See also

- [control_truss_rope_apply](control_truss_rope_apply.md)
- [group_truss_memory](group_truss_memory.md)
- [element_truss_strain](element_truss_strain.md)

## History

- Implemented with the manual reading of the global record and its control record (`F5 W1`); the Professional binary ignores the switch (row `ROPE-APPLY`).
