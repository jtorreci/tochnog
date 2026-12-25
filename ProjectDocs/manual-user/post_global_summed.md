# post_global_summed

The family of `post_*_summed` output records: global sums over the mesh, read with `target_item` or `control_print`.

**Status:** complete

## Description

The `post_*_summed` records hold global sums over the mesh: the node and
element counts, the elements per group, the total volume and mass, the
gravity force, the sum of `node_dof`, the `bounda_force` loads and the
material inertia force. They are output records, not inputs, and each has no
index.

`post_global_summed()` in `post.cc` computes the mesh sums at every post
evaluation; `post_bounda_force_summed` is filled by `bounda()` in `bounda.cc`
and `post_materi_inertia_summed` is accumulated by the element assembly in
`general.cc` and written by `elem.cc`. All of them are computed only when
`post_item_requested()` in `post.cc` reports that a `target_item` or a
`control_print` names the record, so a database file of a run that does not
ask for them is unchanged.

## Syntax

```
target_item <index> -<record> 0 <component>
control_print <index> -<record>
```

## Parameters

| Parameter | Meaning |
| --- | --- |
| `post_node_summed` | One integer: number of active nodes. |
| `post_element_summed` | One integer: number of non-empty elements. |
| `post_group_summed` | One integer per element group, from group 0: non-empty elements of that group. |
| `post_element_volume_summed` | One value: total `element_volume` of the non-empty elements. |
| `post_element_mass_summed` | One value: sum of `group_materi_density` times `element_volume`. |
| `post_force_gravity_summed` | One value per space direction: total mass times the current `force_gravity`. |
| `post_node_dof_summed` | One value per node dof: sum of `node_dof` over the active nodes. |
| `post_bounda_force_summed` | One value per principal dof: sum of the `bounda_force` loads of the current step. |
| `post_materi_inertia_summed` | One value per velocity direction: summed material inertia force. |

## Example

The base model with a material density of 2:

```tochnog
echo -no
number_of_space_dimensions 2
materi_velocity
materi_displacement
materi_stress
end_initia
node 1 0 0
node 2 1 0
node 3 0 1
node 4 1 1
element 1 -quad4 1 2 3 4
group_type 0 -materi
group_materi_elasti_young 0 1
group_materi_elasti_poisson 0 0
group_materi_density 0 2.
group_materi_memory 0 -total_linear
bounda_dof 0 1 -velx
bounda_dof 1 3 -velx
bounda_dof 2 1 -vely
bounda_dof 3 2 -vely
bounda_time 0 0 0 1 0
bounda_time 1 0 0 1 0
bounda_time 2 0 0 1 0
bounda_time 3 0 0 1 0
control_timestep 0 1 1
target_item 0 -post_node_summed 0 0
target_value 0 4 0.
target_item 1 -post_element_summed 0 0
target_value 1 1 0.
target_item 2 -post_element_volume_summed 0 0
target_value 2 1. 1.e-9
target_item 3 -post_element_mass_summed 0 0
target_value 3 2. 1.e-9
target_item 4 -post_group_summed 0 0
target_value 4 1 0.
end_data
```

The database holds `post_node_summed 4`, `post_element_summed 1`,
`post_element_volume_summed 1`, `post_element_mass_summed 2` and
`post_group_summed 1`; the five targets check them.

## Notes

- Every record of the family has no index: `target_item` and `control_print`
  address it at index 0, and the member number selects the component.
- Empty elements (`element_empty -yes`) are left out of `post_element_summed`,
  `post_group_summed`, `post_element_volume_summed`,
  `post_element_mass_summed` and `post_force_gravity_summed`; the value
  `-front` counts as non-empty.
- `post_group_summed` counts every group, from group 0 up to the highest
  group that has a non-empty element.
- `post_bounda_force_summed` sums the `bounda_force` loads over the nodes per
  principal dof; a later `bounda_force` record for the same node and dof
  replaces an earlier one, as in the solved load.
- `post_materi_inertia_summed` is filled when the model has `materi_velocity`
  and the record is requested; the inertia terms of the assembly
  (`inertia_apply -yes` or `control_inertia_apply <index> -yes`) decide its
  values, and without them the record holds zeros. The per-node records
  `node_inertia` are filled as well; see
  [node_force](node_force.md#node_inertia).
- `post_global` (without `_summed`) is another record: it takes a list of
  `-global_*` items such as `-global_volume` and `-global_mass`, which
  `post_global()` in `post.cc` fills into the output records `global_volume`,
  `global_mass` and the like. It does not switch the records of this page on
  or off.
- On `validation-suite/test-2026/post_global_summed1.dat`, four `quad4`
  elements in two groups (densities 2 and 3, volumes 4 and 8, gravity -10)
  give 9 nodes, 4 elements, volume 12, mass 32 and gravity force `0 -320`,
  as the Professional gives.

## Differences with the Professional version

- The Professional fills these records in every run. Here they are computed
  only when a `target_item` or `control_print` asks for one. The values are
  the same. Row `POST-GROUP-VOLUME-ON-DEMAND` of
  [DIVERGENCES-PROFESSIONAL.md](../DIVERGENCES-PROFESSIONAL.md).
- `post_group_summed`: the Professional printed `2 0` for two groups of two
  elements, counting only group 0, while this program counts every group
  (`2 2`). Row `C162-GROUP-SUMMED` of
  [DIVERGENCES-PROFESSIONAL.md](../DIVERGENCES-PROFESSIONAL.md).
- The Professional manual describes `post_global` as a `-yes`/`-no` switch
  that fills the `post_*_summed` records. In this program `post_global` is a
  list of `-global_*` items and has no effect on the records of this page.

## See also

- [post_group_volume_summed](post_group_volume_summed.md)
- [post_force_edge_summed](post_force_edge_summed.md)
- [post_apply](post_apply.md)
- [node_force](node_force.md)
- [check_target](check_target.md)

## History

2026-12-09: the records of the family were implemented and measured against
the Professional 02-08-2026 (tests `post_global_summed1`,
`post_bounda_force_summed1`). 2026-12-10: the per-node `node_inertia` records
filled as well (test `node_inertia_materi1`).
