# force_gravity_geometry

Restricts the gravity body force of `force_gravity` to the elements that lie inside a geometry.

**Status:** complete

## Description

`force_gravity_geometry` gives the region of the mesh that receives the gravity body force of `force_gravity`. Without the record every element of the model gets the gravity load. With it only an element whose nodes all lie inside the geometry gets the load; an element that lies partly inside the geometry gets none, even when its centre is inside.

The record is read by `force_gravity_element_inside()` in `force.cc`, called from `materi.cc` for continuum elements and from `truss.cc` for truss elements. Its definition is `FORCE_GRAVITY_GEOMETRY` in `db_records.cc`: an integer record of two values with no index.

## Syntax

```
force_gravity <g_x> <g_y> [<g_z>]
force_gravity_geometry <geometry_entity> <geometry_index>
```

`force_gravity_geometry` has no index. Its two values are the geometry entity and the index of that geometry, for example `-geometry_quadrilateral 1` or `-geometry_line 2`. Any geometry entity of the program can be used. The gravity vector itself is given by `force_gravity`, which has no index either and one value per space direction; `force_gravity_geometry` requires that record.

## Parameters

| Parameter | Meaning |
|---|---|
| `geometry_entity` | Keyword of the geometry entity that selects the elements, for example `-geometry_quadrilateral` or `-geometry_line`. |
| `geometry_index` | Index of that geometry entity. |

## Example

Two `-quad4` elements in a row, `E = 10`, `nu = 0`, density 1 and gravity `-10` in y. The quadrilateral reaches from `x = -0.5` to `x = 1.45`, so element 1 lies inside and element 2 lies half inside. Only element 1 is loaded.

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
element 1 -quad4 1 2 4 5
element 2 -quad4 2 3 5 6
group_type 0 -materi
group_materi_elasti_young 0 10
group_materi_elasti_poisson 0 0
group_materi_memory 0 -total_linear
group_materi_density 0 1
bounda_dof 0 1 -velx -vely
bounda_dof 1 2 -velx -vely
bounda_dof 2 3 -velx -vely
bounda_dof 3 4 -velx
bounda_dof 4 5 -velx
bounda_dof 5 6 -velx
force_gravity 0 -10
geometry_quadrilateral 1 -0.5 -0.5 1.45 -0.5 -0.5 1.5 1.45 1.5 1.e-3
force_gravity_geometry -geometry_quadrilateral 1
control_timestep 0 1. 1.
target_item 1 -node_dof 4 -disy
target_value 1 -0.5 1.e-10
target_item 2 -node_dof 5 -disy
target_value 2 -0.25 1.e-10
target_item 3 -node_dof 6 -disy
target_value 3 0. 1.e-10
end_data
```

Look at `disy` in the `node_dof` lines of the `.dbs` file: nodes 4 and 5 of the loaded element settle to -0.5 and -0.25, and node 6 of the half-covered element does not move.

```
node_dof  4  0 -0.5 0 -0.5 0 1.25 0 -5 0 0
node_dof  5  0 -0.25 0 -0.25 0 1.25 0 -2.5 0 0
node_dof  6  0 -8.10129741069e-14 0 -8.10129741069e-14 0 1.25 0 -8.11350986396e-13 0 0
```

## Notes

### How the elements are selected

- The test runs per node of the element at the coordinates of the mesh before deformation (`node_start_refined`, projection `PROJECT_EXACT`). The loop stops at the first node that is outside the geometry, so all nodes of the element must be inside.
- The geometry can be any geometry entity, for example `geometry_point`, `geometry_line`, `geometry_circle`, `geometry_quadrilateral` or `geometry_brick`. For `geometry_quadrilateral` the four corners are given in the node order of a `-quad4` (lower left, lower right, upper left, upper right), followed by the tolerance.
- Only the gravity body force of continuum and truss elements is restricted. The gravity of a `node_mass` in `dof.cc` and the water pressure of `force_edge_water` in `area.cc` use the same gravity vector without this geometry test.
- `options_skip_gravity` and `control_options_skip_gravity` switch the gravity off completely, whatever the geometry.

### Related records

- `force_gravity` is the gravity vector; `force_gravity_time` is a multiplication factor as a function of time.
- `mesh_activate_gravity_...` records activate the gravity gradually per element and time; they multiply the same gravity vector.

## Differences with the Professional version

No known differences.

## See also

- [force_point](force_point.md)
- [geometry_options_2026](geometry_options_2026.md)
- [inertia_apply](inertia_apply.md)
