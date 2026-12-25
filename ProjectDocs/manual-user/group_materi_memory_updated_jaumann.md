# group_materi_memory_updated_jaumann

Updated Lagrange memory with a first-order rotation of the stress.

**Status:** complete

## Description

`group_materi_memory -updated_jaumann` is an updated Lagrange memory. The strain increment is the
linear engineering strain of the incremental deformation tensor `F` built from the velocity gradient
on the current geometry. After the elastic and plastic update, the stress is rotated with the
first-order (Jaumann) rotation

```
R = I + 0.5*(F - F^T)
```

so the new stress is `R * sigma * R^T`. The polar rotation of `-updated` is not used.

| Memory | Strain increment | Stress rotation |
|---|---|---|
| `-updated_linear` | linear engineering | none |
| `-updated_area` | linear engineering | none |
| `-updated_jaumann` | linear engineering | `R = I + 0.5*(F - F^T)` |
| `-updated` | polar decomposition of the increment | polar rotation |

The model is useful when a large rotation has to be followed in an updated formulation with the
first-order rotation of the Professional version.

## Syntax

```
group_materi_memory index -updated_jaumann
```

The record holds one integer value; `index` is the element-group index.

## Parameters

| Parameter | Meaning |
|---|---|
| `index` | Integer element-group index. |
| `-updated_jaumann` | Selects this memory for the group. |

There is no default value; the default memory of a group is described on
[group_materi_memory_default](group_materi_memory_default.md).

## Example

A single quad4 in simple shear, `gamma = 0.5` in one step, with `E = 1` and `poisson = 0` on a
fixed mesh. The rotation changes the normal stresses: the targets check `sigxx = 0.125`,
`sigxy = 0.234375` and `sigyy = -0.125`.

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
group_materi_memory 0 -updated_jaumann
mesh -fixed_in_space -fixed_in_space
bounda_dof 0 -ra 1 2 -ra -velx
bounda_dof 1 -ra 3 4 -ra -velx
bounda_dof 2 -ra 1 2 3 4 -ra -vely
bounda_time 1 0. 0.5 1. 0.5
control_timestep 0 1.0 1.
control_timestep_iterations 0 20
target_item 0 -node_dof 4 -sigxx
target_value 0 0.125 1.e-6
target_item 1 -node_dof 4 -sigxy
target_value 1 0.234375 1.e-6
target_item 2 -node_dof 4 -sigyy
target_value 2 -0.125 1.e-6
end_data
```

## Notes

- `materi.cc` `set_deften_etc()` builds `inc_deften = I + grad(v)*dt` on the current geometry and
  takes the linear engineering strain `0.5*(inc_deften + inc_deften^T) - I` as the strain increment.
  It sets `inc_rot = I + 0.5*(inc_deften - inc_deften^T)`.
- `materi.cc` `materi()` rotates the updated stress with that `inc_rot`, and with the same
  rotation the kinematic hardening stress, the intergranular strain and the Maxwell chain stresses.
- `stress.cc` `set_stress()` adds `tr(inc_epe) / compressibility` per step for
  `group_materi_elasti_compressibility`, as for the other linear memories.
- Tendons with this memory keep their direction unrotated (`tendon.cc`).
- `check.cc` `check()` requires `materi_stress` in the initialization part for any
  `group_materi_memory` record.

## Differences with the Professional version

- [In-step geometry of an explicit `mesh -follow_material` step](../DIVERGENCES-PROFESSIONAL.md):
  this program builds the strain increment of a step on the end-of-step geometry, the Professional
  on the start-of-step geometry. One large step of a sheared column differs for this memory; the
  difference vanishes with small steps and does not occur on the default fixed mesh.

## See also

- [group_materi_memory_updated_linear](group_materi_memory_updated_linear.md)
- [group_materi_memory_updated_area](group_materi_memory_updated_area.md)
- [group_materi_memory_default](group_materi_memory_default.md)
- [mesh](mesh.md)

## History

`-updated_jaumann` was added to reproduce the first-order rotation of the Professional version;
before it was implemented the value was rejected in the data part.
