# group_materi_elasti_young_user

User routine for the Young modulus of an element group.

**Status:** partial: the distributed `user_young()` routine is a stub that stops the run; the record and its call are complete

## Description

With `-yes`, the Young modulus of the group is taken from the user routine `user_young()` in
`user.cc` instead of the constant record value. The routine is called for every integration point
and receives the new unknowns, the old history variables, the rotated old stresses and the
`group_materi_elasti_young` value (`0` when that record is absent); it returns the modulus to use.
The Poisson ratio is read from [group_materi_elasti_poisson](group_materi_elasti_poisson.md). A
typical use is a stiffness that degrades with the loading history.

The routine distributed with the program is a stub: it prints
`Error: routine user_young is not programmed.` and stops the run with exit status 1. To use `-yes`
you must edit `user_young()` and rebuild Tochnog. With `-no` (the default) the record has no effect
and the group behaves as if the record were absent.

## Syntax

```
group_materi_elasti_young_user index switch
```

One record per element group.

## Parameters

| Parameter | Meaning |
|---|---|
| `index` | Integer element-group index. |
| `switch` | `-yes` takes the modulus from `user_young()`; `-no` (default) ignores the record. |

The record has no default value; when it is absent the switch is `-no`.

## Example

A single bar element stretched by `0.001` with `group_materi_elasti_young 0 1000.` and the switch
`-no`: the run keeps the record modulus and the node stress is `sigxx = 1`.

```tochnog
echo -no
number_of_space_dimensions 1
materi_velocity
materi_displacement
materi_strain_total
materi_stress
end_initia
node 1 0
node 2 1
element 1 -bar2 1 2
bounda_dof 0 1 -velx
bounda_time 0 0.
bounda_dof 1 2 -velx
bounda_time 1 0.001
group_type 0 -materi
group_materi_elasti_young 0 1000.
group_materi_elasti_young_user 0 -no
control_timestep 0 1. 1.
post_point 1 0.5
target_item 0 -node_dof 2 -sigxx
target_value 0 1. 1.e-9
end_data
```

## Notes

- `db_records.cc` `db_records_initialize()` defines the one-value integer record. `check.cc`
  `check()` has no requirement for it.
- `stress.cc` `set_stress()` enters the constant-Young branch when `group_materi_elasti_young` is
  present or the switch is `-yes`. With `-yes` it calls
  `user_young(new_unknowns, old_hisv, rotated_old_sig, young)` before it reads
  `group_materi_elasti_poisson` and builds `C` and `Cmem` with `elasti.cc` `C_matrix()`. The `k0`
  ratio replaces the Poisson ratio when [group_materi_elasti_k0](group_materi_elasti_k0.md) is
  active.
- `user.cc` `user_young()` is the stub; its argument list is this program's own.
- The other Young laws of the group (`group_materi_elasti_young_power` and
  `group_materi_elasti_young_polynomial`) are evaluated in their own branches and do not call the
  routine.

## Differences with the Professional version

None known. With the distributed stub both programs stop with the same message.

## See also

- [group_materi_elasti_poisson](group_materi_elasti_poisson.md)
- [group_materi_elasti_young_power](group_materi_elasti_young_power.md)
- [group_materi_elasti_k0](group_materi_elasti_k0.md)
