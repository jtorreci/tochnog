# group_materi_elasti_c

Full linear elastic stiffness tensor of a material group, with optional local axes.

**Status:** complete

## Description

`group_materi_elasti_c` gives the 81 components of the fourth-order linear elastic stiffness `C` of
a material group directly. The stress follows `sigma_ij = C_ijkl eps_kl`, where `eps_kl` are the
tensor strain components (the shear components are not doubled). Any anisotropy can be described:
orthotropic rock, layered soils or homogenized composites.

The stiffness is added to any other elastic law of the same group, for example
`group_materi_elasti_young` or [group_materi_elasti_young_power](group_materi_elasti_young_power.md)
with [group_materi_elasti_poisson](group_materi_elasti_poisson.md).

`group_materi_elasti_c_direction` gives the local axes in which `C` is written. Each axis is
normalized; without the record the global axes are used. This page covers both records.

## Syntax

```
group_materi_elasti_c index c_xxxx c_xxxy ... c_zzzz
group_materi_elasti_c_direction index d0x d0y d0z d1x d1y d1z d2x d2y d2z
```

`group_materi_elasti_c` takes exactly 81 values, always in three dimensions even for a 2D model.
The values are read row by row: nine values share the first tensor index pair `(i,j)`, in the
sequence `xx, xy, xz, yx, yy, yz, zx, zy, zz`, and run over the second pair `(k,l)` in the same
sequence. The value at row position `k,l` of row `i,j` is `C_ijkl`.

`group_materi_elasti_c_direction` takes nine values: three global components for each of the three
local axes `dir_0`, `dir_1` and `dir_2`, in that order. The transformed stiffness is
`C_ijkl += dir_pi dir_qj dir_rk dir_sl C'_pqrs`.

## Parameters

| Parameter | Meaning |
|---|---|
| `index` | Integer element-group index. |
| `c_xxxx ... c_zzzz` | The 81 tensor components of the stiffness, in the fixed row-major order described above. |
| `d0x d0y d0z` | Global components of the first local axis. |
| `d1x d1y d1z` | Global components of the second local axis. |
| `d2x d2y d2z` | Global components of the third local axis; the identity is the default. |

There is no default stiffness; `group_materi_elasti_c_direction` defaults to the global axes when it
is absent. A zero axis in `group_materi_elasti_c_direction` stops the run with
`Error: group_materi_elasti_c_direction has a zero direction.`; the axes are normalized, and
orthogonality is not checked.

## Example

The local stiffness has `C_xxxx = 3000` (the other components match an isotropic matrix with
`lambda = 576.923` and `G = 384.615`). The direction record maps local x to global y and local y to
`-global x`. The check reads `sigyy = -35.7692` and `sigxx = -19.2308` at the post point.

```tochnog
echo -no
number_of_space_dimensions 2
materi_velocity
materi_displacement
materi_stress
materi_strain_total
end_initia
bounda_time 0 0 0 100 0
bounda_time 1 0 0 100 0
bounda_time 2 0 -0.01 100 -0.01
bounda_time 3 0 -0.01 100 -0.01
bounda_unknown 0 -ra 1 2 -ra -vely
bounda_unknown 1 -ra 1 3 -ra -velx
bounda_unknown 2 -ra 3 4 -ra -vely
bounda_unknown 3 -ra 2 4 -ra -velx
control_timestep 0 1. 1.
element 1 -quad4 1 2 3 4
group_type 0 -materi
group_materi_memory 0 -total_linear
group_materi_elasti_c 0
  3000 0 0 0 576.9230769 0 0 0 576.9230769
  0 384.6153846 0 384.6153846 0 0 0 0 0
  0 0 384.6153846 0 0 0 384.6153846 0 0
  0 384.6153846 0 384.6153846 0 0 0 0 0
  576.9230769 0 0 0 1346.153846 0 0 0 576.9230769
  0 0 0 0 0 384.6153846 0 384.6153846 0
  0 0 384.6153846 0 0 0 384.6153846 0 0
  0 0 0 0 0 384.6153846 0 384.6153846 0
  576.9230769 0 0 0 576.9230769 0 0 0 1346.153846
group_materi_elasti_c_direction 0 0 1 0 -1 0 0 0 0 1
node 1 0 0
node 2 1 0
node 3 0 1
node 4 1 1
post_point 1 0.5 0.5
target_item 1 -post_point_dof 1 -sigyy
target_value 1 -35.7692 1.e-4
target_item 2 -post_point_dof 1 -sigxx
target_value 2 -19.2308 1.e-4
end_data
```

## Notes

- `db_records.cc` `db_records_initialize()` defines both records. `check.cc` `check()` requires
  `materi_stress` and `materi_velocity` for each of them.
- `stress.cc` `set_stress()` adds the transformed stiffness to `C` and `Cmem` with `+=`, after every
  other elastic law of the group, so it combines with another elastic law and is not scaled by a
  factor applied earlier in the same evaluation.
- `group_materi_elasti_c` is not available with `group_materi_membrane -yes`; the run stops with
  `Error: group_materi_elasti_c is not available with group_materi_membrane -yes.` (no plane-stress
  condensation).
- `group_materi_elasti_c_direction` is only read when `group_materi_elasti_c` exists in the group.

## Differences with the Professional version

- [Zero direction in elasti_c_direction](../DIVERGENCES-PROFESSIONAL.md): this program stops with
  `Error: group_materi_elasti_c_direction has a zero direction.` when a local axis is the zero
  vector. The Professional runs on and gives a degenerate stiffness. Non-unit axes are normalized in
  both programs.

## See also

- [group_materi_elasti_poisson](group_materi_elasti_poisson.md)
- [group_materi_membrane](group_materi_membrane.md)
