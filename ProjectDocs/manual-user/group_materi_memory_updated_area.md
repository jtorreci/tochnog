# group_materi_memory_updated_area

Small-deformation updated Lagrange memory with linear strain increments.

**Status:** complete

## Description

`group_materi_memory -updated_area` selects the updated Lagrange formulation with linear
engineering strain increments. In this program the option is implemented exactly as
`-updated_linear`:

- the strain increment is the linear engineering strain of the incremental deformation tensor,
  built from the velocity gradient on the current geometry;
- the stress is the previous stress plus the elastic stress of the increment, and it is not rotated;
- `group_materi_elasti_compressibility` adds `tr(inc_epe) / compressibility` per step.

No code path updates the area of a loaded surface, so the record has no effect of its own here. It
is accepted so that inputs written for the Professional version, which names this option, run
unchanged.

| Memory | Deformation theory | Stress rotation |
|---|---|---|
| `-updated_linear` | small | none |
| `-updated_area` | small | none |
| `-updated_jaumann` | small | first-order Jaumann rotation |
| `-updated` | large | polar rotation |

## Syntax

```
group_materi_memory index -updated_area
```

The record holds one integer value; `index` is the element-group index.

## Parameters

| Parameter | Meaning |
|---|---|
| `index` | Integer element-group index. |
| `-updated_area` | Selects this memory for the group. |

There is no default value: without the record the group uses the default memory of
[group_materi_memory_default](group_materi_memory_default.md).

## Example

A single quad4 in simple shear to `gamma = 1` with `E = 1` and `poisson = 0`. Because the stress is
not rotated, the targets check `sigxy = 0.5` and `sigxx = sigyy = 0` at the last step.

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
group_materi_memory 0 -updated_area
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

- `db_records.cc` `db_records_initialize()` registers `-updated_area` as a value of
  `group_materi_memory`. `check.cc` `check()` requires `materi_stress` in the initialization part
  for the record.
- `materi.cc` `set_deften_etc()` treats `-UPDATED_AREA` in the same branch as `-UPDATED_LINEAR`
  for the strain increment, the rotation matrices and the previous stress. `stress.cc`
  `set_stress()` also groups it with `-UPDATED_LINEAR` for the compressibility block, and
  `materi.cc` `materi()` leaves its stress unrotated.
- Tendons with this memory keep their direction unrotated, as with `-updated_linear`
  (`tendon.cc`).
- The same behaviour as `-updated_linear` also holds on a `mesh -follow_material`, where the
  strain increments are summed on the moving geometry.

## Differences with the Professional version

None known for the constitutive update. Measurements of this program record that the reference
Professional binary rejects `-updated_area` in an ordinary `group_materi_memory` and accepts it
only inside `incremental_driver`, while this program accepts the value in any group; that
measurement is not yet listed as a row in
[DIVERGENCES-PROFESSIONAL.md](../DIVERGENCES-PROFESSIONAL.md).

## See also

- [group_materi_memory_updated_linear](group_materi_memory_updated_linear.md)
- [group_materi_memory_updated_jaumann](group_materi_memory_updated_jaumann.md)
- [group_materi_memory_default](group_materi_memory_default.md)
- [mesh](mesh.md)

## History

The stress of the linear memories, including this one, is no longer rotated by the incremental
rotation, and the compressibility increment uses the incremental strain (2026-09-29).
