# mesh_activate_gravity_time

Activates the gravity of elements gradually, from the bottom of the mesh to the top, over a time window.

**Status:** partial: `mesh_activate_gravity_time_strain_settlement` and `control_mesh_activate_gravity_apply` are accepted and stored, but no routine reads them.

## Description

`mesh_activate_gravity_time` is used for construction and dumping: the mesh already contains the elements of the future fill, and gravity is switched on for them step by step as a front moves from the bottom to the top of the mesh. The elements below the front carry their full weight; the elements above it are either soft and weightless or completely absent from the calculation.

Each element gets its own start and end time of activation. They are interpolated from the global window `time_start` to `time_end` of the record and from the vertical position of the element within the vertical extent of the selected elements: the lowest coordinate of the element gives its start time and the highest coordinate its end time. Between these two times the gravity of the element is ramped linearly from 0 to its full value; before its start time the gravity is 0 and after its end time it is full.

The selected elements and the behaviour before the start time are set by companion records with the same index:

- without a selection record, the record applies to all elements; otherwise it applies to the elements of `mesh_activate_gravity_element`, the elements of the groups of `mesh_activate_gravity_element_group` and the elements whose nodes all lie in `mesh_activate_gravity_geometry`;
- the first index, scanning upwards, whose selection contains an element decides for that element;
- `mesh_activate_gravity_method` selects `-method2` (the default): an element that is not activated yet stays in the calculation with a reduced stiffness given by `mesh_activate_gravity_stiffness_factor`, or `-method1`: the element is taken out of the calculation until its start time;
- `mesh_activate_gravity_time_initial` keeps an element inactive until a time of birth.

The other two records of the family, `mesh_activate_gravity_time_strain_settlement` and `control_mesh_activate_gravity_apply`, are parsed and stored but not read.

## Syntax

```
mesh_activate_gravity_time                   index time_start time_end
mesh_activate_gravity_element                index element_0 [element_1 ...]
mesh_activate_gravity_element_group          index group_0 [group_1 ...]
mesh_activate_gravity_geometry               index -geometry_xxx gindex
mesh_activate_gravity_method                 index -method1|-method2
mesh_activate_gravity_stiffness_factor       index factor
mesh_activate_gravity_time_initial           index time_of_birth
mesh_activate_gravity_time_strain_settlement index -yes|-no
control_mesh_activate_gravity_apply          index item_0 [item_1 ...]
```

All records are indexed. The index of `mesh_activate_gravity_time` is the key of the family: the selection, method, stiffness factor and birth time of the same index belong to it.

## Parameters

| Record and value | Meaning | Default |
|---|---|---|
| `mesh_activate_gravity_time`: `time_start`, `time_end` | Real times of the global activation window. The element times are interpolated between them; they are used as given when the selected elements have no vertical extent. | required |
| `mesh_activate_gravity_element`: `element_n` | Integer numbers of the elements the record applies to. A variable-length list of at most `DATA_ITEM_SIZE` (190) values. | no selection |
| `mesh_activate_gravity_element_group`: `group_n` | Integer numbers of element groups whose elements the record applies to. A variable-length list of at most 190 values. | no selection |
| `mesh_activate_gravity_geometry`: `-geometry_xxx gindex` | One geometry entity and its geometry index. An element is selected when all its nodes are in that geometry, tested with the start coordinates (`node_start_refined`) and the exact edge of the geometry. | no selection |
| `mesh_activate_gravity_method`: `-method1` or `-method2` | `-method2`: the element keeps its stiffness times the stiffness factor and has no gravity before its start time. `-method1`: the element is out of the calculation until its start time. | `-method2` |
| `mesh_activate_gravity_stiffness_factor`: `factor` | Real factor on the material tangent and on the stress increment of a not yet activated `-method2` element. | `1.e-6` |
| `mesh_activate_gravity_time_initial`: `time_of_birth` | Real time: before it the element is inactive, whatever the window says. | no birth limit |
| `mesh_activate_gravity_time_strain_settlement`: `-yes` or `-no` | Registered for the settlement combination; no routine reads it, so it has no effect. | none |
| `control_mesh_activate_gravity_apply`: `item_n` | Registered list of control items; no routine reads it, so it has no effect. | none |

The vertical coordinate is x in a one-dimensional model, y in a two-dimensional model and z in a three-dimensional model, taken from `node_start_refined` when the node has it and from `node` otherwise. The vertical extent used for the interpolation is the smallest and largest vertical coordinate of the nodes of all elements selected by the index. For an element with lowest coordinate `z_lo` and highest `z_hi`, its start and end times are

`time_start + (time_end - time_start) * (z_lo - z_min) / (z_max - z_min)` and `time_start + (time_end - time_start) * (z_hi - z_min) / (z_max - z_min)`.

The gravity factor is evaluated at the end of the step, `time_current + dtime`:

- 0 while that time is before the time of birth or before the element start time;
- ramping linearly from 0 to 1 between the element start and end times;
- 1 from the element end time on.

The gravity body force of the element is multiplied by this factor. With `-method2` a factor of 0 before activation scales the material tangent and the stress increment by `mesh_activate_gravity_stiffness_factor`. With `-method1` the element is skipped by the element loop and does not count in the group state until the step whose end time is strictly after its start time (and after its time of birth); a node whose elements are all out of the calculation is dormant and is not driven by `bounda_dof` unless `global_node_dof_empty` is `-no`.

## Example

```tochnog
echo -no
number_of_space_dimensions 2
materi_velocity
materi_velocity_integrated
materi_strain_total
materi_stress
end_initia
node 1 0. 0.
node 2 1. 0.
node 3 0. 0.5
node 4 1. 0.5
node 5 0. 1.
node 6 1. 1.
element 1 -quad4 1 2 4 3
element 2 -quad4 3 4 6 5
group_type 0 -materi
group_materi_elasti_young 0 1000.
group_materi_density 0 1.
bounda_dof 0 -node 1 -velx -vely
bounda_dof 1 -node 2 -velx -vely
force_gravity 0. -10.
mesh_activate_gravity_time 0 0. 1.
post_point 1 0.5 0.25
post_point 2 0.5 0.75
control_timestep 0 0.25 1.
target_item 1 -post_point_dof 1 -sigyy
target_value 1 -6.25 1.e-3
target_item 2 -post_point_dof 2 -sigyy
target_value 2 -3.75 1.e-3
end_data
```

The column has two quad4 elements, from y = 0 to y = 0.5 and from y = 0.5 to y = 1, with the bottom edge fixed. The window runs from t = 0 to t = 1 over the full height, so the lower element is activated from t = 0 to t = 0.5 and the upper one from t = 0.5 to t = 1. With the default `-method2` the upper element has no gravity and the reduced stiffness during the first half. At t = 1 the gravity is fully active; the `post_point_dof` record gives `sigyy` -6.25 at the lower post point and -3.75 at the upper one.

## Output

The records write nothing of their own. They change the gravity body force, the element stiffness and, with `-method1`, the set of elements in the calculation. The GiD print option `print_gid_mesh_activate_gravity` / `control_print_gid_mesh_activate_gravity` selects whether all elements or only those active at the printed time are written: with `-no`, the default, only the active elements are written; with `-yes` every element is written.

## Notes

- `mesh_activate_gravity_factor()`, `mesh_activate_gravity_index()`, `mesh_activate_gravity_selected()`, `mesh_activate_gravity_window()`, `mesh_activate_gravity_range()`, `mesh_activate_gravity_vertical()` and `mesh_activate_gravity_active()` are in `mesh.cc`. The factor is applied to the gravity force in `materi.cc`; with `-method2` the stiffness factor scales the tangent and the stress increment there as well.
- `-method1` is handled by `mesh_activate_gravity_method1_any()` and `mesh_activate_gravity_in_calculation()` in `mesh.cc`, called from `elem()` in `elem.cc`, `group.cc` and `bounda_node_dormant()` in `bounda.cc`.
- The geometry of `mesh_activate_gravity_geometry` is tested on every node of the element; one node outside the geometry is enough to leave the element unselected. When the selected elements have no vertical extent (all nodes at the same height), the element window is the global `time_start` to `time_end`.
- `mesh_activate_gravity_time_strain_settlement` is registered in `db_records.cc` with one integer value per index and has no reader in the source tree, as does `control_mesh_activate_gravity_apply`. `strain_settlement_parameters` works without the settlement switch; `strain_settlement_creep()` in `materi.cc` reads `mesh_activate_gravity_time` at index 0 only and takes its `time_start` as the activation time of the element.
- Validation inputs in `validation-suite/test-2026/`: `mesh_activate_gravity_time1`, `mesh_activate_gravity_method1`, `mesh_activate_gravity_method1_step_end1`, `mesh_activate_gravity_method1_step_end2`, `mesh_activate_gravity_method1_macro1`, `mesh_activate_gravity_method1_strain_total1`, `mesh_activate_gravity_method1_empty_no1`, `mesh_activate_gravity_threads1` and `control_print_gid_mesh_activate_gravity1` to `4`.

## Differences with the Professional version

No known differences.

## See also

- [force_gravity_geometry](force_gravity_geometry.md)
- [strain_settlement_parameters](strain_settlement_parameters.md)
- [global_node_dof_empty](global_node_dof_empty.md)
- [group_time](group_time.md)

## History

The family was aligned with the manual and the Professional binary on 2026-10-10 (F4 T8): indexed records, bottom-to-top interpolation, `-method2` as default and the stiffness factor. `-method1` taking the element out of the calculation, the strict start-time comparison and the macro coordinate rounding followed on 2026-12-06.

- 2026-12-26 (C231): a one-dimensional model uses x as the vertical coordinate; before, it read a coordinate the
  model does not have and every element got the whole window. Guarded by the suite input `mesh_act_grav_1d`.
