# interface_gap_apply

Switches the `group_interface_gap` records on or off for the whole calculation.

**Status:** complete

## Description

`group_interface_gap` ([group_interface](group_interface.md)) gives an interface group a gap: the interface stays closed, and builds stress, while its accumulated normal strain is at or below that gap, and it is open, with no stress at all, above it. `interface_gap_apply` is a global switch for those records:

- `-yes`, the default, applies every `group_interface_gap` record as written.
- `-no` ignores every `group_interface_gap` record; all interfaces then use the default gap 0 and open as soon as their accumulated normal strain is positive.

Use `-no` to compare a calculation with the gap records switched off, or to run a model whose input files carry gap values that you do not want in this calculation. The record has no index: one value applies to the whole calculation.

Without any `group_interface_gap` record the gap is 0 anyway, so `-no` changes nothing in that case.

## Syntax

```
interface_gap_apply -yes
interface_gap_apply -no
```

The record is a switch without an index. Write it in the data part, next to the `group_interface` records.

## Parameters

| Parameter | Meaning |
|---|---|
| `-yes` | Apply the `group_interface_gap` records. This is the default when the record is absent. |
| `-no` | Ignore every `group_interface_gap` record; all interfaces use the gap 0. |

## Example

One `-quad4` interface element in 2D with the elastic stiffness 1000 in the normal direction and 500 in the tangential direction, side 1 fixed and side 2 pulled apart by 0.001 in the y direction. The group has the gap `1.e20`, which would keep the interface closed under tension. With `interface_gap_apply -no` the gap record is ignored, the gap is 0, so the interface opens and carries no stress.

```tochnog
echo -no
number_of_space_dimensions 2
materi_velocity
materi_displacement
materi_stress
end_initia
node 1 0 0
node 2 1 0
node 3 0 0
node 4 1 0
element 1 -quad4 1 2 3 4
group_type 0 -materi
group_interface 0 -yes
group_interface_materi_elasti_stiffness 0 1000. 500.
group_interface_gap 0 1.e20
interface_gap_apply -no
bounda_dof 10 -ra 1 2 -ra -velx -vely
bounda_time 10 0. 0. 100. 0.
bounda_dof 20 -ra 3 4 -ra -velx
bounda_time 20 0. 0. 100. 0.
bounda_dof 21 -ra 3 4 -ra -vely
bounda_time 21 0. 0. 1. 1.e-3
control_timestep 10 1. 1.
end_data
```

The stress of both integration points in the `.dbs` file, and the state of the gap rule:

```
element_interface_intpnt_stress  1  0 0 0 0
element_interface_intpnt_gap_status  1  -opened -opened
```

Change the value of the record to `-yes` and the same input stays with the gap `1.e20`: the interface remains closed, the normal stress is 1 = 1000 times 0.001, and the status is `-closed`:

```
element_interface_intpnt_stress  1  1 0 1 0
element_interface_intpnt_gap_status  1  -closed -closed
```

## Notes

- `interface_element()` in `interface.cc` reads the record with `db_get_if_exists()` on index 0 for every interface element and falls back to `-yes` when the record is absent. The record is defined in `db_records.cc` as an integer value of length 1 in the `CONTROL` record class, without an index.
- `-no` only switches off the gap. The other interface options keep working: the tension limit of `group_interface_materi_plasti_tension_direct` still opens the interface in traction.
- An interface group without a `group_interface_gap` record already uses the gap 0, so the switch has no effect on that group.
- The opening comparison uses a tolerance of 1e-12 on the accumulated normal strain, so the round-off normal strain of a sheared interface does not open it. This tolerance is independent of the switch.
- The record the manual mentions under the name `control_interface_gap_apply` is not implemented; this record is the only switch for the gap records.

## Differences with the Professional version

- This program implements `interface_gap_apply`; the Professional stops on the record with an unknown-data message (row `IFACE-GAP-APPLY` in `DIVERGENCES-PROFESSIONAL.md`). The `control_interface_gap_apply` record, which the manual describes as overruling this one, has no entry in the manual and is not implemented here.

## See also

- [group_interface](group_interface.md)
- [group_interface_groundflow_total_pressure_tension](group_interface_groundflow_total_pressure_tension.md)
- [element_interface_intpnt_direction](element_interface_intpnt_direction.md)

## History

Added on 2026-11-02, following the description in the manual; the Professional rejects the record.
