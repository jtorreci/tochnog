# control_materi_updated_apply

Switches the default material memory and converts updated memory for the timesteps of one control index.

**Status:** partial: the `-no` conversion is applied only in the stress evaluation (`set_stress()` in `stress.cc`); the element kinematics still see the original memory.

## Description

`control_materi_updated_apply <index> <-yes|-no>` selects the material memory
treatment for the timesteps of the `control_timestep` record with the same
index.

With `-yes`, a material group that has no `group_materi_memory` record uses
`-updated` during that index instead of the normal default. Explicit
`group_materi_memory` records are not changed. With `-no`, any material memory
equal to `-updated` or `-updated_without_rotation` is converted to
`-updated_linear` during that index; other memory values are unchanged. The
conversion is made in the stress evaluation `set_stress()` only, so the element
kinematics still use the original memory.

Without the record at the current index nothing is switched: an unspecified
group keeps its default memory (`-total_linear` with `materi_displacement`,
otherwise `-updated_linear`), and an explicit `group_materi_memory` record is
used as written. The record is useful to run one phase with updated
large-rotation kinematics and another phase with linear kinematics in one input
file.

## Syntax

```
control_materi_updated_apply <index> <-yes|-no>
```

`control_materi_updated_apply` is an `INTEGER` control record of length 1 with
data class `CONTROL`, indexed by the control index (`db_records.cc`). It has no
companion record.

## Parameters

| Parameter | Meaning |
|---|---|
| `index` | Control index, the same index as the `control_timestep` record whose timesteps receive the switch. |
| `-yes` | For a group without `group_materi_memory`, use `-updated` during this index. Explicit memory records are not changed. |
| `-no` | In `set_stress()`, convert `-updated` and `-updated_without_rotation` to `-updated_linear` during this index. Other memory values are unchanged. |
| absent | No switch; the default memory applies to unspecified groups and explicit records are used as written. Any value other than `-yes` or `-no` also has no effect. |

## Example

A single `-quad4` block in simple shear with velocity kinematics, Young's
modulus 1, Poisson ratio 0 and no `group_materi_memory` record. At control
index 0 `control_materi_updated_apply 0 -yes` makes the unspecified memory
`-updated`, so the targets report `sigxx` 0.231098, `sigxy` 0.420739 and
`sigyy` -0.228598:

```tochnog
echo -no
number_of_space_dimensions 2
materi_velocity
materi_velocity_integrated
materi_stress
end_initia
node 1  0 0
node 2  1 0
node 3  0 1
node 4  1 1
element 1  -quad4 1 2 3 4
group_type 0  -materi
group_materi_elasti_young 0  1.0
group_materi_elasti_poisson 0  0.0
bounda_dof 0  -ra 1 2 -ra -velx
bounda_dof 1  -ra 3 4 -ra -velx
bounda_dof 2  -ra 1 2 3 4 -ra -vely
bounda_time 1  0. 1. 1. 1.
control_materi_updated_apply 0  -yes
control_timestep 0  0.01 1.
control_timestep_iterations 0  20
target_item 0  -node_dof 4 -sigxx
target_value 0  0.231098 1.e-5
target_item 1  -node_dof 4 -sigxy
target_value 1  0.420739 1.e-5
target_item 2  -node_dof 4 -sigyy
target_value 2  -0.228598 1.e-5
target_item 3  -node_dof 3 -sigxy
target_value 3  0.420739 1.e-5
end_data
```

## Notes

- Implementation: metadata in `db_records_initialize()` (`db_records.cc`).
  There are two readers. For `-yes`, `materi_memory_default()` in `general.cc`
  returns `-updated` when the record at the current `ICONTROL` is `-yes`; every
  `GROUP_MATERI_MEMORY` reader calls this default before reading the explicit
  record (`materi.cc`, `stress.cc`, `elem.cc`, `tendon.cc`). For `-no`,
  `set_stress()` in `stress.cc` calls `control_materi_gate_off()` in
  `general.cc` and converts `-updated` or `-updated_without_rotation` to
  `-updated_linear`.
- The `-yes` direction leaves explicit `group_materi_memory` records unchanged.
  The `-no` direction changes only the local memory value used in
  `set_stress()`; the element kinematics are not converted.
- See [group_materi_memory_default](group_materi_memory_default.md) for the
  default memory without a record.

## Differences with the Professional version

- `control_materi_updated_apply -yes`: the GNU follows the manual and makes an
  unspecified memory `-updated` (simple shear gives `sigxx` 0.231098, `sigxy`
  0.420739 and `sigyy` -0.228598). The Professional binary ignores `-yes` and
  stays linear (`sigxx` 0, `sigxy` 0.5, `sigyy` 0) for every kinematics and
  index. This is a deliberate divergence. See `C21` in
  [DIVERGENCES-PROFESSIONAL.md](../DIVERGENCES-PROFESSIONAL.md).
- The `-no` direction behaves the same in both versions.

## See also

- [group_materi_memory_default](group_materi_memory_default.md)
- [control_timestep](control_timestep.md)
