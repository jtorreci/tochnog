# group_materi_memory_total_linear

Total Lagrange memory with linear engineering strains.

**Status:** complete

## Description

`group_materi_memory -total_linear` is a total Lagrange formulation. The deformation gradient `F`
is measured from time 0 and the strain is the linear engineering strain
`0.5*(F + F^T) - I`. Rigid-body rotations are neglected and the stress is not rotated.

The strain increment of a step is the difference of the linear engineering strains at the two time
points. The stress at the new time point is the previous stress plus the elastic stress of that
incremental strain. An initial stress prescribed with `control_reset_dof` is therefore kept when
the displacements do not change, and the element is in equilibrium with it after the next solve.

`-total_linear` is the default memory of a group that has `materi_displacement` in the initialization
part and no `group_materi_memory` record; see
[group_materi_memory_default](group_materi_memory_default.md).

| Memory | Kinematics | Strain measure |
|---|---|---|
| `-updated` | updated Lagrange | rate-of-deformation, polar rotation of the stress |
| `-updated_linear` | updated Lagrange | linear engineering strain of the increment |
| `-total_linear` | total Lagrange | linear engineering strain from time 0 |
| `-total` | total Lagrange | finite strain, polar rotation |

## Syntax

```
group_materi_memory index -total_linear
```

The record holds one integer value; `index` is the element-group index. The initialization part
contains `materi_velocity`, `materi_displacement` and
`materi_stress`.

## Parameters

| Parameter | Meaning |
|---|---|
| `index` | Integer element-group index. |
| `-total_linear` | Selects this total Lagrange formulation for the group. |

The record has no default value on its own; the default memory of a group is described on
[group_materi_memory_default](group_materi_memory_default.md).

## Example

A column of two quad4, bottom fixed and top moved one unit in x in a single step, with `E = 1` and
`poisson = 0`. The memory is `-total_linear`, so the deformation stays linear and the coordinates do
not move with the displacement dof. The targets check `disx = 0.5` and `sigxx = 0` at node 3.

```tochnog
echo -no
number_of_space_dimensions 2
materi_velocity
materi_displacement
materi_strain_total
materi_stress
end_initia
node 1 0 0
node 2 1 0
node 3 0 1
node 4 1 1
node 5 0 2
node 6 1 2
element 1 -quad4 1 2 3 4
element 2 -quad4 3 4 5 6
group_type 0 -materi
group_materi_elasti_young 0 1.0
group_materi_elasti_poisson 0 0.0
group_materi_memory 0 -total_linear
bounda_dof 0 -ra 1 2 -ra -velx -vely
bounda_dof 1 -ra 5 6 -ra -velx
bounda_dof 2 -ra 5 6 -ra -vely
bounda_time 1 1.
control_timestep 0 1.0 1.0
control_timestep_iterations 0 100
target_item 0 -node_dof 3 -disx
target_value 0 0.5 1e-06
target_item 1 -node_dof 3 -sigxx
target_value 1 0.0 1e-06
end_data
```

## Notes

- `materi.cc` `set_deften_etc()` builds the total deformation gradients from the displacement and
  takes `new_ept` as the linear engineering strain of `new_deften`. The old total strain `old_ept`
  is derived from the old deformation gradient, also when `materi_strain_total` is present. Only
  with `strain_settlement_parameters` does the old strain stay the dof value.
- `stress.cc` `set_stress()` keeps the incremental formulation for `-total_linear`: the stress is
  the previous stress plus `C : inc_epe`, not a recomputation from the total strain. It checks that
  `materi_velocity`, `materi_displacement` and `materi_stress` are initialized.
- `elem.cc` does not move the node coordinates by the displacement dof when the memory is
  `-total_linear`.
- `group_materi_elasti_compressibility` adds `tr(inc_epe) / compressibility` per step in the linear
  memories, including this one.
- `-total_linear` is one of the small-deformation memories accepted by `strain_volume`;
  `-updated`, `-updated_without_rotation`, `-total` and `-total_piola` are rejected there
  (`materi.cc` `strain_volume_setup()`).

## Differences with the Professional version

- [Volumetric strain with `group_materi_elasti_compressibility`](../DIVERGENCES-PROFESSIONAL.md):
  this program adds `tr(inc_epe) / compressibility` per step, so a two-bar series problem gives the
  analytic `-0.005` for every time step. The reference Professional binary keeps the legacy
  `tr(new_epe - old_epe)` increment and its result depends on the time step.

## See also

- [group_materi_memory_default](group_materi_memory_default.md)
- [group_materi_memory_updated_linear](group_materi_memory_updated_linear.md)
- [group_materi_memory_updated_area](group_materi_memory_updated_area.md)
- [group_materi_memory_updated_jaumann](group_materi_memory_updated_jaumann.md)
- [control_reset_dof](control_reset_dof.md)
