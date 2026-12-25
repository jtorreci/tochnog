# mesh

Sets the mesh motion per space dimension; the Professional name of the GNU record `options_mesh`.

**Status:** Professional alias

## Description

`mesh` sets, for each space dimension, whether the mesh nodes follow the material or stay fixed in space. It is the Professional name of the GNU record `options_mesh`; both names are accepted and stored under `options_mesh`.

- `-fixed_in_space`: the nodes stay fixed in that direction.
- `-follow_material`: the nodes move with the material velocity in that direction.

Without a `mesh` or `options_mesh` record the mesh is `-fixed_in_space`. With `materi_displacement` the mesh is always `-fixed_in_space`, whatever the record says. A `node_mesh` record overrules the switch for a single node.

## Syntax

```
mesh switch_x [switch_y [switch_z]]
```

One switch per space dimension: `switch_x` for x, `switch_y` for y and `switch_z` for z. A 1D model takes one value, a 2D model two, a 3D model three. For example:

```
mesh -follow_material -follow_material
```

in a 2D model makes both directions follow the material.

The record is defined as `OPTIONS_MESH` in `db_records_initialize()` in `db_records.cc`: INTEGER, `number_of_space_dimensions` values, no index. `db_number()` in `database.cc` maps the keyword `mesh` to `OPTIONS_MESH`. `top()` in `top.cc` sets the default and the `materi_displacement` rule; `locate()` in `locate.cc` moves the nodes; `general()` in `general.cc` reads the record and passes it to `node_options_mesh()` in `general.cc`, which reads the per-node `node_mesh` override.

## Parameters

| Parameter | Meaning |
|---|---|
| `switch_x`, `switch_y`, `switch_z` | One switch per space dimension: `-fixed_in_space` keeps the nodes fixed in that direction, `-follow_material` moves them with the material velocity. Default `-fixed_in_space`. |

## Example

```tochnog
(
Single quad4 bar stretched by 50 percent with an explicit fixed mesh:
the linear strain is 0.5, so sigxx = 0.5.
)
echo -no
number_of_space_dimensions 2
materi_velocity
materi_strain_total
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
bounda_dof 0 -ra 1 3 -ra -velx
bounda_dof 1 1 -vely
bounda_dof 2 -ra 2 4 -ra -velx
bounda_time 2 1.0
mesh -fixed_in_space -fixed_in_space
control_timestep 0 0.01 0.5
control_timestep_iterations 0 20
target_item 0 -node_dof 2 -sigxx
target_value 0 0.5 1e-06
end_data
```

The target `sigxx` 0.5 at node 2 of the stretched bar passes: with the mesh fixed in space the linear strain is 0.5.

## Notes

- The GNU manual (2014) gives `-follow_material` as the default. The program uses `-fixed_in_space`.
- The legacy GNU spelling `options_mesh` is accepted as well.
- `node_mesh` overrides this record for one node; see [node_mesh](node_mesh.md).
- Other readers of the record are `map.cc`, `contact.cc`, `beam.cc`, `truss.cc`, `spring.cc`, `conspr.cc` and `general.cc`, for the material convection terms, the element geometry and the contact prediction.

## Differences with the Professional version

- For an explicit `-follow_material`, the GNU builds the velocity gradient of the step on the end-of-step geometry and moves the mesh in every equilibrium iteration; the Professional uses the start-of-step geometry and moves the mesh once per step. Both converge to the same answer as the step size decreases. Id: `F3-INSTEP`, see [DIVERGENCES-PROFESSIONAL.md](../DIVERGENCES-PROFESSIONAL.md).
- The GNU accepts both `mesh` and the legacy name `options_mesh`; the Professional rejects `options_mesh`. Id: `DIALECT`, see [DIVERGENCES-PROFESSIONAL.md](../DIVERGENCES-PROFESSIONAL.md).

## See also

- [node_mesh](node_mesh.md)
- [convection_apply](convection_apply.md)

## History

- The default became `-fixed_in_space`, as in the Professional version (`C8`, `F3`, 2026-10-07). Before, the default was `-follow_material`.
