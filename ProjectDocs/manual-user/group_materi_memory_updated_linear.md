# group_materi_memory_updated_linear

Updated Lagrange memory with linear engineering strains.

**Status:** complete

## Description

`group_materi_memory -updated_linear` is a small-deformation updated Lagrange formulation. The
strain increment of a step is the linear engineering strain of the incremental deformation tensor,
built from the velocity gradient on the current geometry. The stress is the previous stress plus the
extra stress of that increment and is not rotated; rigid-body rotations are neglected.

`-updated_linear` is the default memory of a group without a `group_materi_memory` record when
`materi_displacement` is absent; see
[group_materi_memory_default](group_materi_memory_default.md).

| Memory | Kinematics | Strain measure |
|---|---|---|
| `-updated_linear` | updated Lagrange | linear engineering strain of the increment |
| `-updated_area` | updated Lagrange | same as `-updated_linear` here |
| `-updated` | updated Lagrange | rate-of-deformation, polar rotation of the stress |
| `-total_linear` | total Lagrange | linear engineering strain from time 0 |
| `-total` | total Lagrange | finite strain, polar rotation |

## Syntax

```
group_materi_memory index -updated_linear
```

The record holds one integer value; `index` is the element-group index.

## Parameters

| Parameter | Meaning |
|---|---|
| `index` | Integer element-group index. |
| `-updated_linear` | Selects this memory for the group. |

There is no default value of this record; without it the group uses the default memory described on
[group_materi_memory_default](group_materi_memory_default.md).

## Example

A single quad4 in simple shear to `gamma = 1` with `E = 1` and `poisson = 0`. No rotation is
applied, so the targets check `sigxy = 0.5` and `sigxx = sigyy = 0` at the last step.

```tochnog
echo -no
number_of_space_dimensions 2
materi_velocity
materi_velocity_integrated
materi_stress
end_initia
node 1 0 0
node 2 1 0
node 3 0 1
node 4 1 1
element 1 -quad4 1 2 3 4
group_type 0 -materi
group_materi_elasti_young 0 1.0
group_materi_elasti_poisson 0 0.0
group_materi_memory 0 -updated_linear
bounda_dof 0 -ra 1 2 -ra -velx
bounda_dof 1 -ra 3 4 -ra -velx
bounda_dof 2 -ra 1 2 3 4 -ra -vely
bounda_time 1 0. 1. 1. 1.
control_timestep 0 0.01 1.
control_timestep_iterations 0 20
target_item 0 -node_dof 4 -sigxy
target_value 0 0.5 1.e-6
target_item 1 -node_dof 4 -sigxx
target_value 1 0. 1.e-6
target_item 2 -node_dof 4 -sigyy
target_value 2 0. 1.e-6
end_data
```

## Notes

- `materi.cc` `set_deften_etc()` builds `inc_deften = I + grad(v)*dt` with the velocity gradient on
  the current geometry for every memory option, takes the linear engineering strain
  `0.5*(inc_deften + inc_deften^T) - I` as the increment and adds it to the accumulated strain.
  `materi.cc` `materi()` adds the extra stress to the previous stress without rotating it.
- `group_materi_elasti_compressibility` adds `tr(inc_epe) / compressibility` per step
  (`stress.cc` `set_stress()`).
- Any `group_materi_memory` record requires `materi_stress` in the initialization part for
  `check.cc` `check()`.
- With `materi_displacement` in the initialization part the combination is accepted and one warning
  is printed (`check.cc` `check_updated_linear_displacement()`); the velocity, stress and strain are
  the same as without the displacement dof.
- Tendons with this memory keep their direction unrotated (`tendon.cc`).
- On the default mesh the geometry does not move, so a prescribed 30 % compression accumulates the
  engineering strain `-0.3`. With an explicit `mesh -follow_material` the increments are summed on
  the moving geometry.

## Differences with the Professional version

- [`-updated_linear` together with `materi_displacement`](../DIVERGENCES-PROFESSIONAL.md): this
  program accepts the combination and prints one warning, because the Professional rejects a valid
  input. The results equal the run without the displacement dof; remove `materi_displacement` for
  Professional-compatible input.
- [In-step geometry of an explicit `mesh -follow_material` step](../DIVERGENCES-PROFESSIONAL.md):
  this program builds the strain increment of a step on the end-of-step geometry, the Professional
  on the start-of-step geometry. The difference vanishes with small steps and does not occur on the
  default fixed mesh.

## See also

- [group_materi_memory_default](group_materi_memory_default.md)
- [group_materi_memory_updated_area](group_materi_memory_updated_area.md)
- [group_materi_memory_updated_jaumann](group_materi_memory_updated_jaumann.md)
- [group_materi_memory_total_linear](group_materi_memory_total_linear.md)
- [mesh](mesh.md)

## History

The stress of `-updated_linear` is no longer rotated by the incremental rotation and the
compressibility increment uses the incremental strain; the strain increment is built on the current
geometry also for an explicit record.
