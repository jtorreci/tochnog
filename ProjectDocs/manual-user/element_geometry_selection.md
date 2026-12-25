# element_geometry_selection

The records that decide when an element counts as inside a geometry, for a diagnostic list, a deletion or a local refinement.

**Status:** complete

## Description

Several commands select elements with a geometry record. An element is not a point, so such a command needs a rule for when the element counts as "in" the geometry, and the delete and local refinement commands have a few more switches that adjust what they do with the selected elements. This page groups those records:

- `geometry_method` is the membership method of a geometry for the diagnostic list [element_geometry_present](element_geometry_present.md), for `dependency_geometry` and for the geometry selectors of `control_mesh_truss_distribute_mpc`.
- `control_mesh_delete_geometry_method`, `control_mesh_delete_geometry_projection_type` and `control_mesh_delete_geometry_direct` adjust `control_mesh_delete_geometry`.
- `control_mesh_refine_locally_not_method`, `control_mesh_refine_locally_only_method` and `control_mesh_refine_locally_minimal_size` adjust `control_mesh_refine_locally` with its `_not` and `_only` geometries.

Every record is indexed by the geometry number or by the control index of the command it belongs to; the index is not written in the syntax line here, see the syntax table below.

## Syntax

```
geometry_method <geometry_index> <method>
control_mesh_delete_geometry_method <control_index> <method>
control_mesh_delete_geometry_projection_type <control_index> <type>
control_mesh_delete_geometry_direct <control_index> <switch>
control_mesh_refine_locally_not_method <control_index> <method>
control_mesh_refine_locally_only_method <control_index> <method>
control_mesh_refine_locally_minimal_size <control_index> <minimal_size>
```

The first record takes the index of the geometry record it applies to. The other six take the control index of the command they adjust.

## Parameters

| Parameter | Meaning |
|---|---|
| `geometry_index` | Index of the geometry record whose membership method is set. |
| `control_index` | Control index of `control_mesh_delete_geometry` or of `control_mesh_refine_locally` (and its `_not` and `_only` records). |
| `method` | `-all`: every node of the element is in the geometry. `-any`: at least one node is in the geometry. `-average`: the middle coordinate of the element, the mean of its node coordinates, is in the geometry. |
| `type` | `-project_inside`: everything inside the geometry counts (for a circle the whole disk plus the tolerance). `-project_exact`: only a point within the tolerance of the geometry edge counts. |
| `switch` | `-yes`: the selected elements are deleted at once in the first step. `-no`: they are deleted gradually over the time steps. |
| `minimal_size` | An element whose size, the largest distance between two of its nodes, is below `minimal_size` is not refined. |

| Record | Values | Default |
|---|---|---|
| `geometry_method` | `-all`, `-any`, `-average` | `-all` |
| `control_mesh_delete_geometry_method` | `-all`, `-any`, `-average` | `-all` |
| `control_mesh_delete_geometry_projection_type` | `-project_inside`, `-project_exact` | `-project_inside` |
| `control_mesh_delete_geometry_direct` | `-yes`, `-no` | `-no` |
| `control_mesh_refine_locally_not_method` | `-all`, `-any` | `-all` |
| `control_mesh_refine_locally_only_method` | `-all`, `-any` | `-all` |
| `control_mesh_refine_locally_minimal_size` | a length, 0 or more | `0` (no size limit) |

## Example

A mesh of four `-tria3` on the unit squares 0..1 and 1..2. Four geometries: `geometry_quadrilateral 7` holds no node but the middle coordinate of element 1, geometry 8 only the middle coordinate of element 3, geometry 9 the whole mesh and geometry 10 the right square. `geometry_method 7 -average` lists element 1 in geometry 7 at the start of the step; `control_mesh_delete_geometry` deletes element 3 by its middle coordinate and `control_mesh_refine_locally` refines the two left triangles, which are allowed by `-only` (all nodes in geometry 9) and not excluded by `-not`, whose rule is all nodes in geometry 10.

```tochnog
echo -no
number_of_space_dimensions 2
materi_velocity
materi_displacement
materi_stress
end_initia
node 1 0 0
node 2 1 0
node 3 2 0
node 4 0 1
node 5 1 1
node 6 2 1
element 1 -tria3 1 2 5
element 2 -tria3 1 5 4
element 3 -tria3 2 3 6
element 4 -tria3 2 6 5
group_type 0 -materi
group_materi_memory 0 -total_linear
group_materi_elasti_young 0 1000.
group_materi_elasti_poisson 0 0.3
geometry_line 1 0 0 2 0 0.01
geometry_line 2 0 0 0 1 0.01
bounda_dof 0 -geometry_line 1 -vely
bounda_dof 1 -geometry_line 2 -velx
geometry_quadrilateral 7 0.5 0.1 0.95 0.1 0.5 0.55 0.95 0.55 0.001
geometry_quadrilateral 8 1.4 0.1 1.9 0.1 1.4 0.55 1.9 0.55 0.001
geometry_quadrilateral 9 -0.01 -0.01 2.01 -0.01 -0.01 1.01 2.01 1.01 0.001
geometry_quadrilateral 10 0.9 -0.1 2.01 -0.1 0.9 1.1 2.01 1.1 0.001
print_element_geometry_present -yes
geometry_method 7 -average
control_timestep 0 0.1 0.1
control_mesh_delete_geometry 0 -geometry_quadrilateral 8
control_mesh_delete_geometry_method 0 -average
control_mesh_delete_geometry_projection_type 0 -project_inside
control_mesh_delete_geometry_direct 0 -yes
control_mesh_refine_locally 0 100.
control_mesh_refine_locally_dof 0 -nothing
control_mesh_refine_locally_only 0 -geometry_quadrilateral 9
control_mesh_refine_locally_only_method 0 -all
control_mesh_refine_locally_not 0 -geometry_quadrilateral 10
control_mesh_refine_locally_not_method 0 -all
control_mesh_refine_locally_minimal_size 0 0.5
end_data
```

Look at the `element_geometry_present` lines of the `.dbs` file: element 1 is present in geometry 7 (its middle coordinate is inside, no node is), elements 1, 2 and 4 have all nodes in geometry 9, and element 4 has all nodes in geometry 10. Element 3 was in geometries 9 and 10 as well at the start of the step, but its line is gone because the element itself is deleted in that step.

```
element_geometry_present  1  -geometry_quadrilateral 7 -geometry_quadrilateral 9
element_geometry_present  2  -geometry_quadrilateral 9
element_geometry_present  4  -geometry_quadrilateral 9 -geometry_quadrilateral 10
```

The mesh at the end has 10 elements and 10 nodes: the two left triangles (elements 1 and 2) are refined, which adds the mid-edge nodes of the left square; the right-lower triangle (element 4, all nodes in geometry 10) is not refined, it is split in two only to follow the new mid-edge node on its edge x = 1; the right-upper triangle was element 3 and is deleted.

## Notes

### The membership methods

`element_in_geometry()` in `geometry.cc` holds the three methods shared by all commands:

- `-all`: the element is selected when every node of it is in the geometry, i.e. it is completely inside.
- `-any`: the element is selected when at least one of its nodes is in the geometry, i.e. it is partially inside.
- `-average`: the element is selected when its middle coordinate, the mean of its node coordinates, is in the geometry. The geometry is then tested as a point (`geometry()` with a coordinate instead of a node), so the node-based geometry options (`geometry_boundary`, `geometry_mpc`, `geometry_element_geometry`, `geometry_element_group`) and the per-geometry `geometry_node_type` do not apply.

### Which record belongs to which command

- `geometry_method` (index = geometry number) does not change the delete or refine commands; each of them has its own method record. It is read by `geometry_method_get()` in `geometry.cc` for `element_geometry_present` (`element_geometry_present_calculate()`), for `dependency_geometry` (`dependency_geometry_contains()` in `group.cc`) and for the geometry selectors of `control_mesh_truss_distribute_mpc` (`td_element_selected()` in `mpc.cc`).
- `control_mesh_delete_geometry_method`, `control_mesh_delete_geometry_projection_type` and `control_mesh_delete_geometry_direct` belong to `control_mesh_delete_geometry` of the same control index. Each of the three can only be used together with that delete record, as `input_check_required()` in `input.cc` enforces (unless `check_combination -no` is given).
- `control_mesh_refine_locally_not_method` belongs to `control_mesh_refine_locally_not`, and `control_mesh_refine_locally_only_method` to `control_mesh_refine_locally_only`, of the same control index; `control_mesh_refine_locally_minimal_size` belongs to `control_mesh_refine_locally`. The `_not` and `_only` geometries require `control_mesh_refine_locally` themselves. These combinations are checked by `input_check_required()` in `input.cc` too.

### The delete command

`delete_geom()` in `delete.cc` first tests every node with the geometry (using the `node_start_refined` coordinates and the projection type) and then every element with `element_in_geometry()` and the delete method. With `control_mesh_delete_geometry_direct -yes` the selected elements are removed completely in the first step, also when a `control_mesh_delete_geometry_factor` record is present; with `-no` (default) the factor spreads the deletion over the time steps, and the partially deleted elements carry `element_delete_factor` and `element_rhside_delete` in the `.dbs` database. Such a `.dbs` file runs again as input.

With `-project_inside` (default) the inside of the geometry counts: for a circle the whole disk plus the tolerance. With `-project_exact` only a point within the tolerance of the geometry edge counts. For a geometry whose inside test does not depend on the projection type, such as a quadrilateral or a line, both values give the same result. A per-geometry `geometry_projection_type` overrides `control_mesh_delete_geometry_projection_type` for its geometry, see the notes on [element_geometry_present](element_geometry_present.md).

### The local refinement

`refine_locally()` in `refine_l.cc` refines an element when its residue criterion holds, when it is allowed by `control_mesh_refine_locally_only` (with the method `control_mesh_refine_locally_only_method`: `-all` needs all nodes in that geometry, `-any` one node), when it is not excluded by `control_mesh_refine_locally_not` (with `control_mesh_refine_locally_not_method`: `-all` excludes the element when all its nodes are in that geometry, `-any` when one node is), and when its size is not below `control_mesh_refine_locally_minimal_size`. The size of an element is the largest distance between two of its nodes; a `minimal_size` of 0, the default, sets no limit. The element test is `element_in_geometry()` with `-project_exact` and `node_start_refined` coordinates. Note that `control_mesh_refine_locally` works on `-tria3`, `-tria6`, `-tet4`, `-tet10`, `-bar2` and `-bar3` elements; other element types in the mesh stop the run (`Error: illegal element for CONTROL_MESH_REFINE_LOCALLY detected.`).

### Invalid values

A value outside the lists above is an input error naming the record, `Error detected for data item : <record>`: for example `geometry_method -only`, `control_mesh_delete_geometry_method -average` with a misspelled word, or a delete switch that is not `-yes` or `-no`.

## Differences with the Professional version

- `control_mesh_delete_geometry` with a circle: this program deletes the filled circle by default and follows `control_mesh_delete_geometry_projection_type`; the Professional tests the circle edge only, whatever the record and `geometry_projection_type` say, which corresponds to `-project_exact` (row `DELETE-PROJECTION-TYPE`). This program keeps the filled default because deleting only the elements on the edge would leave disconnected regions.
- Invalid method, projection type and switch values stop the run here with an input error; the Professional ignores them, runs a refine `-average` as `-any`, and stops on an internal assertion for `geometry_method -only` (row `U4-METHOD-VALUES`).
- The partially deleted elements and their `.dbs` lines, and the gravity case of a node shared only by partially deleted elements, agree with the Professional; see [delete_factor_element_matrix_scaling](delete_factor_element_matrix_scaling.md).

## See also

- [element_geometry_present](element_geometry_present.md)
- [geometry_node_type](geometry_node_type.md)
- [delete_factor_element_matrix_scaling](delete_factor_element_matrix_scaling.md)

## History

- `control_mesh_refine_locally_only` used `-any` before F5 T4 U4 (2026-11-08); it uses `-all` since then, as the manual and the Professional.
- The input checks of the method, projection type and switch values were added in F5 T4 U4 (2026-11-08).
- The `.dbs` lines of the partially deleted elements were added in C124 (2026-11-27) and the gravity case fixed in C145 (2026-12-04).
