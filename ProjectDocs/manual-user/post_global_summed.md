# post_global_summed (post_*_summed output records)

## Description

Output records of the Professional `post_global` family (manual 6.936):
global sums over the mesh, read with `target_item` or `control_print`.
Implemented since 2026-12-09 (BACKLOG C162):

| Record | Values | Meaning |
|---|---|---|
| `post_node_summed` | 1 integer | number of nodes |
| `post_element_summed` | 1 integer | number of non-empty elements |
| `post_group_summed` | 1 integer per group (group 0 first) | non-empty elements of each element group |
| `post_element_volume_summed` | 1 | total volume of the non-empty elements |
| `post_element_mass_summed` | 1 | sum of `group_materi_density` x element volume |
| `post_force_gravity_summed` | ndim | total mass x the current `force_gravity` (with its `force_gravity_time` factor) |
| `post_node_dof_summed` | one per node dof | sum of `node_dof` over the nodes |

`post_group_volume_summed` and `post_force_edge_summed` were already
available. Empty elements (`element_empty`) are left out, as in
`post_group_volume_summed`.

They are computed only when a `target_item` or a `control_print` asks
for them, so other database files do not change.

## Usage

```
target_item 3 -post_element_mass_summed 0 0
target_value 3 32. 1.e-10
target_item 4 -post_force_gravity_summed 0 1
```

The index is always 0; the last number is the entry (component).

## Example

`validation-suite/test-2026/post_global_summed1.dat`: four quad4 in two
groups (densities 2 and 3, volumes 4 and 8), gravity -10: 9 nodes, 4
elements, volume 12, mass 32, gravity force (0, -320); all equal to the
Professional 02-08-2026.

## Differences with the Professional version

- The Professional fills these records in every run (`post_global`
  default `-yes`); the GNU only on demand (DIVERGENCES
  POST-GROUP-VOLUME-ON-DEMAND, class A). Same values.
- `post_group_summed`: the Professional prints `2 0` for this example (two
  elements per group), counting only group 0, while its own
  `validation_14_mesh` output counts every group (0 1640 224); the GNU
  counts every group (`2 2`). DIVERGENCES C162-GROUP-SUMMED (class D).
- `post_bounda_force_summed` (2026-12-09): the `bounda_force` loads of the
  current time, summed over the nodes per principal dof (velx vely for a
  mechanical model). Where two records load the same node and dof, the
  last one counts, as in the solved load. Professional 02-08-2026 with
  5 / 5 on one node and -2 in y on another: `5 3`. Test
  `post_bounda_force_summed1`.
- `post_materi_inertia_summed` (2026-12-09): the material inertia force
  (mass times acceleration, without the gravity share) summed over all
  nodes, prescribed nodes included, one value per velocity direction.
  Needs `materi_velocity` and the inertia switched on
  (`control_inertia_apply -yes`). Professional 02-08-2026 on a mesh falling
  under gravity: `0 -8.1436e-3` (the sum of its `node_inertia` records);
  the GNU gives the same sum (test `post_materi_inertia_summed1`). Since
  2026-12-10 the per-node `node_inertia` records are filled as well
  (= Professional, see [node_force](node_force.md#node_inertia), test
  `node_inertia_materi1`).
