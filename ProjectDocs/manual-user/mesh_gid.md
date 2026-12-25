# mesh_gid

Geometry, meshing-condition and condition-assignment records for the GiD batch mesher.

**Status:** complete

## Description

The `mesh_gid_*` records describe a geometric model, the meshing conditions of its objects, and the parts of the mesh that belong to a boundary condition. They are read by `mesh_gid_batch()` in `mesh_gid.cc`, which runs at a control index where [control_mesh_gid_batch](control_mesh_gid_batch.md) is `-yes`. That record writes the model to the GiD batch script `GidMeshBatch.bch` and, when a `gid` executable is on `PATH`, runs GiD to mesh it into `<index>.dat`, which [control_input](control_input.md) can read at the same control index.

This page is an overview of the family: there is no data record named `mesh_gid`. Without an active `control_mesh_gid_batch` record the `mesh_gid_*` records are accepted and ignored.

Each object has an index of its own. A record that describes a property of an object (a radius, an element group, a meshing size) carries the index of that object. References from one object to another, such as the two end points of a line, are GiD numbers, not record indices; section "GiD numbers" explains how they are counted.

## Syntax

```
mesh_gid_point_coord                  index x y                 (2D)  or  index x y z          (3D)
mesh_gid_line_point                   index point_0 point_1
mesh_gid_line_element_group           index group
mesh_gid_line_size                    index size
mesh_gid_line_structured_nel          index nel
mesh_gid_line_structured_size         index size
mesh_gid_line_structured_concentrate  index weight_start weight_end
mesh_gid_arc_coord                    index x_0 y_0 x_1 y_1 x_2 y_2
mesh_gid_circle_coord                 index x y
mesh_gid_circle_radius                index radius
mesh_gid_circle_hollow                index -yes|-no
mesh_gid_circle_element_group         index group
mesh_gid_rectangle_coord              index x_0 x_1 y_0 y_1
mesh_gid_rectangle_hollow             index -yes|-no
mesh_gid_rectangle_element_group      index group
mesh_gid_cylinder_coord               index x y z
mesh_gid_cylinder_normal              index normal_x normal_y normal_z
mesh_gid_cylinder_radius              index radius
mesh_gid_cylinder_height              index height
mesh_gid_cylinder_hollow              index -yes|-no
mesh_gid_cylinder_element_group       index group
mesh_gid_sphere_coord                 index x y z
mesh_gid_sphere_radius                index radius
mesh_gid_sphere_hollow                index -yes|-no
mesh_gid_sphere_element_group         index group
mesh_gid_surface_line                 index line_0 line_1 ...
mesh_gid_surface_element              index element_type
mesh_gid_surface_element_group        index group
mesh_gid_surface_structured_nel       index nel_0 nel_1 ...
mesh_gid_surface_structured_size      index size
mesh_gid_volume_surface               index surface_0 surface_1 ...
mesh_gid_volume_element_group         index group
mesh_gid_assign_conditions_point      index point_0 point_1 ...
mesh_gid_assign_conditions_line       index line_0 line_1 ...
mesh_gid_assign_conditions_surface    index surface_0 surface_1 ...
mesh_gid_size                         element_size
```

Every record except `mesh_gid_size` starts with an integer `index` that identifies the object or the surface or volume it belongs to. The types below are those of `db_records.cc`: a coordinate, radius, size or weight is a real number, a point, line, surface or volume number, a count, an element group and a switch are integers.

## Parameters

### Points and lines

| Record | Values | Meaning |
|---|---|---|
| `mesh_gid_point_coord` | `index x y` in 2D, `index x y z` in 3D | A point. The record holds `ndim` real values, so its length follows the number of space dimensions. |
| `mesh_gid_line_point` | `index point_0 point_1` | A straight line between two GiD points. |
| `mesh_gid_line_element_group` | `index group` | Element group of the line. |
| `mesh_gid_line_size` | `index size` | Element size on the line. |
| `mesh_gid_line_structured_nel` | `index nel` | Number of elements on the line when it is meshed structured. |
| `mesh_gid_line_structured_size` | `index size` | Element size on the structured line. |
| `mesh_gid_line_structured_concentrate` | `index weight_start weight_end` | Mesh concentration at the start and the end of the structured line. Each weight must lie in the closed interval [-1, 1]. |

The five property records of a line (`element_group`, `size`, `structured_nel`, `structured_size`, `structured_concentrate`) use the index of its `mesh_gid_line_point` record. Without a property record the corresponding GiD command is not written.

### Two-dimensional objects

| Record | Values | Meaning |
|---|---|---|
| `mesh_gid_circle_coord` | `index x y` | Centre of a circle. |
| `mesh_gid_circle_radius` | `index radius` | Radius of the circle. Required for every circle. |
| `mesh_gid_circle_hollow` | `index -yes` or `-no` | `-yes`: only the edge of the circle is created, as two arcs, without its surface. Default `-no`, a filled circle surface. |
| `mesh_gid_circle_element_group` | `index group` | Element group of the circle surface. |
| `mesh_gid_arc_coord` | `index x_0 y_0 x_1 y_1 x_2 y_2` | An arc through three points. |
| `mesh_gid_rectangle_coord` | `index x_0 x_1 y_0 y_1` | A rectangle between the corners (x_0, y_0) and (x_1, y_1). |
| `mesh_gid_rectangle_hollow` | `index -yes` or `-no` | `-yes`: the surface of the rectangle is deleted, so only its four lines remain. Default `-no`. |
| `mesh_gid_rectangle_element_group` | `index group` | Element group of the rectangle surface. |

### Three-dimensional objects

| Record | Values | Meaning |
|---|---|---|
| `mesh_gid_cylinder_coord` | `index x y z` | Centre of the base of a cylinder. |
| `mesh_gid_cylinder_normal` | `index normal_x normal_y normal_z` | Direction of the cylinder axis. Required for every cylinder. |
| `mesh_gid_cylinder_radius` | `index radius` | Radius of the cylinder. Required. |
| `mesh_gid_cylinder_height` | `index height` | Height of the cylinder. Required. |
| `mesh_gid_cylinder_hollow` | `index -yes` or `-no` | `-yes`: the volume of the cylinder is deleted, for example to leave an excavation; its four surfaces remain. Default `-no`. |
| `mesh_gid_cylinder_element_group` | `index group` | Element group of the cylinder volume. |
| `mesh_gid_sphere_coord` | `index x y z` | Centre of a sphere. |
| `mesh_gid_sphere_radius` | `index radius` | Radius of the sphere. Required. |
| `mesh_gid_sphere_hollow` | `index -yes` or `-no` | `-yes`: the volume of the sphere is deleted. Default `-no`. |
| `mesh_gid_sphere_element_group` | `index group` | Element group of the sphere volume. |

The radius, normal, height, hollow and group records use the index of the `_coord` record of their object.

### Surfaces and volumes

| Record | Values | Meaning |
|---|---|---|
| `mesh_gid_surface_line` | `index line_0 line_1 ...` | One surface, bounded by the listed GiD lines. The number of lines is free; at most `DATA_ITEM_SIZE` values fit in a record. |
| `mesh_gid_surface_element` | `index element_type` | Element type requested for the mesh of this surface. Default linear: `-tria3` in a two-dimensional model, `-tet4` in a three-dimensional model. |
| `mesh_gid_surface_element_group` | `index group` | Element group of the surface elements. |
| `mesh_gid_surface_structured_nel` | `index nel_0 nel_1 ...` | Number of structured elements on each line of the surface. The record must hold one number per line of the `mesh_gid_surface_line` record with the same index. A positive number sets the elements of that line; a zero or negative number leaves that line unset. |
| `mesh_gid_surface_structured_size` | `index size` | Element size of the structured surface. |
| `mesh_gid_volume_surface` | `index surface_0 surface_1 ...` | One volume, bounded by the listed GiD surfaces, in a three-dimensional model. |
| `mesh_gid_volume_element_group` | `index group` | Element group of the volume elements. |

The `_element`, `_element_group`, `_structured_nel` and `_structured_size` records of a surface use the index of its `mesh_gid_surface_line` record; `mesh_gid_volume_element_group` uses the index of its `mesh_gid_volume_surface` record.

The element type accepts these words: `-tria3`, `-tria6`, `-quad4`, `-quad8`, `-quad9`, `-tet4`, `-tet10`, `-hex8`, `-hex20` and `-hex27`. The triangle words select triangles and the quad and hex words select quadrilaterals; `-tria6`, `-quad8`, `-tet10` and `-hex20` request quadratic elements of the first kind and `-quad9` and `-hex27` of the second kind. `-tet4` is the default of a three-dimensional model and needs no command in the batch file.

### Boundary conditions and element size

| Record | Values | Meaning |
|---|---|---|
| `mesh_gid_assign_conditions_point` | `index point_0 point_1 ...` | Nodes on these GiD points are assigned to `geometry_list` `index`. The index is 1 to 10. |
| `mesh_gid_assign_conditions_line` | `index line_0 line_1 ...` | Nodes on these GiD lines are assigned to `geometry_list` `index`. The index is 11 to 20. |
| `mesh_gid_assign_conditions_surface` | `index surface_0 surface_1 ...` | Nodes on these GiD surfaces are assigned to `geometry_list` `index`. The index is 21 to 30. |
| `mesh_gid_size` | `element_size` | Element size of the mesh. The record has no index: exactly one real value. Required. |

Each condition record writes one assignment in the batch script, which maps the selected nodes to the `geometry_list` index. The indices of a condition family start at the first index of its range and follow without gaps: index 12 alone in the line family is an error, because index 11 is missing.

### GiD numbers

The point, line and surface numbers in `mesh_gid_line_point`, `mesh_gid_surface_line`, `mesh_gid_volume_surface` and the `mesh_gid_assign_conditions_*` records are GiD numbers, not record indices. GiD numbers the entities in the order in which the batch script creates them:

1. points, then lines, each in index order;
2. circles, arcs, rectangles, cylinders and spheres, each type in index order;
3. surfaces (`mesh_gid_surface_line`), then volumes (`mesh_gid_volume_surface`).

Each object adds a fixed number of entities:

| Object | Points | Lines | Surfaces | Volumes |
|---|---|---|---|---|
| point | 1 | | | |
| line | | 1 | | |
| circle | 1 | 1 | 1 | |
| hollow circle | 2 | 2 | | |
| arc | 3 | 1 | | |
| rectangle | 4 | 4 | 1 (none when hollow) | |
| cylinder | 4 | 6 | 4 | 1 (none when hollow) |
| sphere | 2 | 4 | 4 | 1 (none when hollow) |
| surface | | | 1 | |
| volume | | | | 1 |

With `echo -yes` the run reports the numbers that each object receives:

```
generated by MESH_GID_RECTANGLE index: 1
   point numbers: 1 2 3 4
   line numbers: 1 2 3 4
   surface numbers: 1
```

The group, size and condition records are written in terms of these numbers, therefore the numbering must be known before a line or surface record refers to another object.

### Input checks

All checks run before the batch file is opened, so a bad input leaves no partial batch file on disk; the run stops with exit status 1.

- `mesh_gid_size` is missing: `Error detected for data item : mesh_gid_size`.
- A circle without `mesh_gid_circle_radius`, a cylinder without its normal, radius or height, a sphere without its radius: `Error detected for data item :` that record, with its index.
- A concentration weight outside [-1, 1]: `Error: the weights of mesh_gid_line_structured_concentrate need to be between -1 and +1.`
- A `mesh_gid_surface_structured_nel` record whose number of values differs from the number of lines of the surface: `Error: mesh_gid_surface_structured_nel needs one number for each line of mesh_gid_surface_line.`
- A condition index outside its range: `Error: the index of <record> needs to be <first> up to <last>.` A gap in a condition family: `Error: the indices of <record> need to start at <first> without gaps; index <index> is missing.`
- A three-dimensional model with an arc record: `Error detected for data item : mesh_gid_arc_coord`. A cylinder, a sphere or a volume in a model that is not three-dimensional: `Error: inconsistent with number_of_space_dimensions.`

## Example

A rectangle of 4 by 2 with a `-quad9` surface mesh, a structured element count on each of its four lines, the two bottom lines assigned to `geometry_list 11`, and a global element size of 0.5.

```tochnog
echo -no
number_of_space_dimensions 2
end_initia
mesh_gid_rectangle_coord 1 0. 4. 0. 2.
mesh_gid_rectangle_element_group 1 1
mesh_gid_surface_line 1 1 2 3 4
mesh_gid_surface_element 1 -quad9
mesh_gid_surface_structured_nel 1 4 2 4 2
mesh_gid_assign_conditions_line 11 1 2
mesh_gid_size 0.5
control_mesh_gid_batch 10 -yes
end_data
```

The run writes `GidMeshBatch.bch` in the working directory. With GiD on `PATH` it also writes the mesh to `10.dat`; without it the run prints a warning and keeps the batch file. Change to `echo -yes` to see the GiD numbers that the rectangle and the surface receive.

## Output

- `GidMeshBatch.bch`, the GiD batch script, written at the control index of a `-yes` `control_mesh_gid_batch` record.
- `mesh_gid.gid/mesh_gid.dat`, the mesh that GiD writes, which Tochnog copies to `<index>.dat`; the temporary project directory and the batch file are then removed.
- With `echo -yes`, the number report of every object and of every condition assignment on standard output.

## Notes

- The batch script writes coordinates and sizes with six significant digits.
- `mesh_gid_circle_*` records have no effect in a three-dimensional model: no circle command is written.
- A filled circle takes one surface number in the count for the objects that follow it, but the `echo -yes` report prints no surface number for it.
- `mesh_gid_line_size` and `mesh_gid_line_structured_size` write the same GiD command; either record serves.
- A hollow circle is written as two arcs with the upper and the lower half of the circle.
- The implementation is `mesh_gid_check()` (the input checks) and `mesh_gid_write()` (the batch script) in `mesh_gid.cc`.

## Differences with the Professional version

- Invalid `mesh_gid_*` input stops the GNU version with exit status 1 before any file is written; the Professional version writes a partial batch file and exits with status 0: [MESH-GID-BATCH-ERRORS](../DIVERGENCES-PROFESSIONAL.md#mesh-gid-batch-errors).
- Without a `gid` executable on `PATH`, the GNU version prints a warning, keeps the batch file and continues; the Professional version prints its failed-to-generate message: [MESH-GID-BATCH-ERRORS](../DIVERGENCES-PROFESSIONAL.md#mesh-gid-batch-errors).
- A `mesh_gid_assign_conditions_*` index below its range is an input error in the GNU version and is silently ignored by the Professional version: [MESH-GID-BATCH-ERRORS](../DIVERGENCES-PROFESSIONAL.md#mesh-gid-batch-errors).
- For the tested supported objects, the batch file is equal to the Professional output, including the Professional-suspect group command of `mesh_gid_volume_element_group`: [MESH-GID-BATCH-ERRORS](../DIVERGENCES-PROFESSIONAL.md#mesh-gid-batch-errors).

## See also

- [control_mesh_gid_batch](control_mesh_gid_batch.md)
- [control_input](control_input.md)
- [geometry_list](geometry_list.md)

## History

The family and its batch writer were implemented against the batch file format of the Professional binary of 02-08-2026 (owner decision 2026-11-24); the batch file is compared byte for byte with the Professional output in the suite.
