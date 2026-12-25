# group_materi_memory_default

The memory formulation that a `-materi` element group uses when it has no `group_materi_memory`
record.

**Status:** complete

## Description

`group_materi_memory` selects how a material group integrates strains and stresses over a time
step. The record is optional. A group without it gets a default, evaluated by `general.cc`
`materi_memory_default()` on every read:

| Input state | Default memory |
|---|---|
| `control_materi_updated_apply` is `-yes` at the control index of the current step | `-updated` |
| else, `materi_displacement` is in the initialization part | `-total_linear` |
| else | `-updated_linear` |

An explicit `group_materi_memory` record on the group always overrides the default.

The value `-no` of `control_materi_updated_apply` works in the opposite direction: for that time
step a group whose explicit record is `-updated` or `-updated_without_rotation` has its stress
integration treated as `-updated_linear`. The switch is read in `stress.cc` `set_stress()` only, so
the element kinematics (`materi.cc` `materi()` and `set_deften_etc()`, `elem.cc`, `tendon.cc`)
still use the memory of the explicit record.

The default `-updated_linear` is a small-deformation formulation. The previous stress is increased
by the elastic stress of the linear incremental strain and the result is not rotated. A single
quad4 sheared to `gamma = 1` with `E = 1` and `poisson = 0` ends at `sigxy = 0.5` and
`sigxx = sigyy = 0`. The large-deformation memories `-updated`, `-total` and `-total_piola` rotate
the stress and give other values.

## Syntax

The default needs no input: omit `group_materi_memory` for the group.

To change the default for chosen time steps:

```
control_materi_updated_apply index -yes|-no
```

## Parameters

| Parameter | Meaning |
|---|---|
| `index` | Integer control index of `control_materi_updated_apply`. The value that applies to a time step is the one at the control index of that step. |
| `-yes` | Integrate a group without `group_materi_memory` as `-updated` for these time steps. |
| `-no` | Treat the stress integration of a group whose `group_materi_memory` is `-updated` or `-updated_without_rotation` as `-updated_linear` for these time steps. |

## Example

A single quad4 in simple shear, `gamma = 1`, `E = 1`, `poisson = 0`, with no `group_materi_memory`
record, so the default `-updated_linear` applies. The targets check `sigxy = 0.5` and
`sigxx = sigyy = 0` at the last step.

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
control_timestep 0  0.01 1.
control_timestep_iterations 0  20
target_item 0  -node_dof 4 -sigxy
target_value 0  0.5 1.e-6
target_item 1  -node_dof 4 -sigxx
target_value 1  0. 1.e-6
target_item 2  -node_dof 4 -sigyy
target_value 2  0. 1.e-6
end_data
```

## Notes

- `general.cc` `materi_memory_default()` is the one source of the default for every reader:
  `materi.cc` `set_deften_etc()`, `stress.cc` `set_stress()`, `elem.cc` and `tendon.cc` call it and
  then look for an explicit `group_materi_memory`.
- The kinematic consequences of each value are in the pages of
  [group_materi_memory_updated_linear](group_materi_memory_updated_linear.md),
  [group_materi_memory_total_linear](group_materi_memory_total_linear.md),
  [group_materi_memory_updated_area](group_materi_memory_updated_area.md) and
  [group_materi_memory_updated_jaumann](group_materi_memory_updated_jaumann.md).
- Any explicit `group_materi_memory` record requires `materi_stress` in the initialization part
  (`check.cc` `check()`). The default applies when the record is absent and needs no such check.
- With `materi_displacement` and no memory record the group runs `-total_linear`, so the node
  coordinates are not moved by the displacement dof (`elem.cc`) and the stress is the previous
  stress plus the elastic stress of the incremental linear strain.
- `-updated_without_rotation` and `-total_piola` are GNU extensions kept for old inputs.

## Differences with the Professional version

- [The `-yes` switch of `control_materi_updated_apply`](../DIVERGENCES-PROFESSIONAL.md): this
  program follows the manual and makes an unspecified memory `-updated` for the listed time steps.
  The reference Professional binary ignores `-yes` and keeps the linear default.
- [The GNU-only memory `-updated_without_rotation`](../DIVERGENCES-PROFESSIONAL.md): accepted here
  for old inputs; the Professional manual does not list it.
- [The GNU-only memory `-total_piola`](../DIVERGENCES-PROFESSIONAL.md): accepted here as a total
  formulation; the Professional manual does not list it.

## See also

- [control_materi_updated_apply](control_materi_updated_apply.md)

## History

This page described the older default `-updated` and the alignment of the default with the
Professional version; the default is now `-updated_linear`, or `-total_linear` with
`materi_displacement`.
