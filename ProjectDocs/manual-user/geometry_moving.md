# geometry_moving

Excavates the elements that a moving geometrical entity passes through the mesh.

**Status:** complete

## Description

`geometry_moving` models an excavation by an entity that moves through a mesh that cannot follow the excavation zones, for example a tunnel boring machine in complex geology. An entity (a point with a radius, a triangle, a quadrilateral, a tetrahedron or a hexahedron) appears at a start time, translates with a constant velocity until an end time, and stays where it is afterwards. The elements the entity passes are excavated:

- an element that lies completely in the swept region is removed, together with the nodes that no element uses any more;
- an element that lies partly in the swept region keeps the stiffness of its remaining part: it gets a delete factor of `1 - part` and acts as a partly deleted element with a frozen released load, as [delete_factor_element_matrix_scaling](delete_factor_element_matrix_scaling.md) describes.

The excavation is permanent: everything that was inside the entity at any moment stays excavated after the entity has moved on. The delete factor of an element ramps linearly from 1, at its first entry time, to `1 - part`, at its last entry time, and stays there; a factor at or below `1.e-6` removes the element.

`control_geometry_moving index -initialise` determines, once at the start of its control index, which part of every element the entities excavate and when. Put it before the `control_timestep` records of the excavation and, preferably, on a control index of its own without a timestep.

## Syntax

```
geometry_moving                   index entity
geometry_moving_parameter         index vertex_0 ... [radius]
geometry_moving_operat            index -translate
geometry_moving_operat_parameter  index vx [vy [vz]]
geometry_moving_operat_time       index start_time end_time
geometry_moving_n                 index ntime nspace
control_geometry_moving           index -initialise
```

## Parameters

| Record | Parameter | Meaning | Default |
|---|---|---|---|
| `geometry_moving` | `entity` | The moving entity: `-geometry_point` (a circle in two dimensions, a sphere in three, with a radius), `-geometry_triangle`, `-geometry_quadrilateral` (2D or 3D), `-geometry_tetrahedral`, `-geometry_hexahedral` (3D). | required |
| `geometry_moving_parameter` | `vertex_n` | Real start coordinates of every vertex in the node order of the similar element: 1 vertex for a point, 3 for a triangle, 4 for a quadrilateral, 4 for a tetrahedron, 8 for a hexahedron, `ndim` values each. | required |
| `geometry_moving_parameter` | `radius` | Real radius of a `-geometry_point`; one extra value after the vertex. | required for a point |
| `geometry_moving_operat` | `-translate` | The only motion: a constant velocity. | required |
| `geometry_moving_operat_parameter` | `v` | Real velocity, one value per space direction. | required |
| `geometry_moving_operat_time` | `start_time`, `end_time` | Real times: the entity exists at `start_time`, moves until `end_time` and then stays; `end_time` must not be smaller than `start_time`. | required |
| `geometry_moving_n` | `ntime` | Integer number of time intervals; the sample moments are `start_time + i*(end_time-start_time)/ntime` for i = 0 to `ntime`. | 100 |
| `geometry_moving_n` | `nspace` | Integer number of sample points per direction of an element: `nspace`, `nspace^2`, `nspace^3` points for 1D, 2D and 3D elements. | 5 |
| `control_geometry_moving` | `-initialise` | Determine the excavated part and the times of all elements from all `geometry_moving` entities. | required |

- The six `geometry_moving*` records belong to the same entity index. `control_geometry_moving` has its own control index and initializes all entities. The five companion `geometry_moving*` records are only accepted at an index that also carries a `geometry_moving` record.
- `geometry_moving` is not a geometry entity and cannot be used as an entity in a geometry reference. `geometry_moving` and `geometry_moving_operat` hold one integer keyword value after the index; `geometry_moving_operat_time` and `geometry_moving_n` hold two values; `geometry_moving_operat_parameter` holds `ndim` values; `geometry_moving_parameter` is a variable-length real record (`db_records.cc`).
- An unsupported entity stops the run with `Error: geometry_moving needs -geometry_point, -geometry_triangle, -geometry_quadrilateral (2D, 3D), -geometry_hexahedral or -geometry_tetrahedral (3D).`
- A missing required record or a wrong parameter count stops the run with a message that names the record, for example `Error: geometry_moving_parameter needs the coordinates of every vertex (plus the radius for -geometry_point).` and `Error: geometry_moving_operat_parameter of -translate needs one velocity per space direction.`
- An operator other than `-translate` stops the run with `Error: geometry_moving_operat only allows -translate.`; a `control_geometry_moving` value other than `-initialise` stops it with `Error: control_geometry_moving only allows -initialise.`
- `geometry_moving_n` with `ntime` or `nspace` below 1 stops the run with `Error: geometry_moving_n needs ntime >= 1 and nspace >= 1.`

## Example

```tochnog
echo -no
number_of_space_dimensions 2
materi_velocity
materi_displacement
materi_stress
end_initia
node 1 0. 0.
node 2 0.5 0.
node 3 1. 0.
node 4 0. 0.5
node 5 0.5 0.5
node 6 1. 0.5
node 7 0. 1.
node 8 0.5 1.
node 9 1. 1.
element 1 -quad4 1 2 4 5
element 2 -quad4 2 3 5 6
element 3 -quad4 4 5 7 8
element 4 -quad4 5 6 8 9
group_type 0 -materi
group_materi_elasti_young 0 1.e4
group_materi_memory 0 -total_linear
geometry_moving 10 -geometry_point
geometry_moving_parameter 10 -0.5 0.25 0.1
geometry_moving_operat 10 -translate
geometry_moving_operat_parameter 10 1. 0.
geometry_moving_operat_time 10 0. 2.
geometry_moving_n 10 20 10
control_geometry_moving 5 -initialise
end_data
```

A circle of radius 0.1 starts at (-0.5, 0.25) and moves to the right with velocity (1, 0) from time 0 to 2, so it sweeps the band y = 0.15 to 0.35. The two lower elements lie 0.2 of their height 0.5 in that band, which gives the part 0.4; the upper elements are not touched. The initialisation writes for elements 1 and 2: part 0.4, entry times 0.4 and 0.9 for element 1 (0.9 and 1.4 for element 2), and leave times 0.5 and 1 for element 1 (1 and 1.5 for element 2).

## Output

`control_geometry_moving -initialise` writes per touched element:

- `element_geometry_moving element index` — the index of the `geometry_moving` entity;
- `element_geometry_moving_part element part` — the excavated part of the element;
- `element_geometry_moving_in_time element t0 t1` — the first and the last entry time;
- `element_geometry_moving_out_time element t0 t1` — the first and the last leave time, only when some part leaves again.

A new initialisation replaces all these records.

## Notes

- `geometry_moving_initialise()` and `geometry_moving_apply()` in `geometry_moving.cc` do the work; `step_start()` in `top.cc` calls the initialisation once at the first step of its control index and the application at every step.
- The sample points of an element are the midpoints of `nspace` equal cells per direction, weighted by the element measure, for tensor-product elements (`-bar2`, `-bar3`, `-bar4`, 2-node `-truss`, `-beam` and `-truss_beam`, `-quad4`, `-quad9`, `-quad16`, `-hex8`, `-hex27`). For the simplices (`-tria3`, `-tria6`, `-tet4`, `-tet10`) the cell midpoints of the collapsed square or cube on the corner nodes are used. Every other element type (prism, interface, spring) is sampled at its nodes with equal weights.
- The part is the weighted fraction of the sample points that are inside the entity at one of the tested moments. For each sample point the entry time is the tested moment before the first moment it is inside (the start time when it is inside at the start) and the leave time is the last moment it is inside before it is outside; the element records hold the smallest and the largest of these times over its sample points.
- The entity is placed at its start position and the sample points are moved back over the translation for each tested moment. The entity is tested with the ordinary geometry check of its type, on a scratch geometry index, so the per-geometry options of the user geometries (`geometry_node_type`, `geometry_element_group`, `geometry_line_eps_iso`, ...) do not apply to the moving entity.
- With several entities an element takes the entity with the largest part; on equal parts the lower entity index stays.
- The application starts after the first entry time and sets `element_delete_factor`; the delete factor path and the frozen released load are those of [delete_factor_element_matrix_scaling](delete_factor_element_matrix_scaling.md).

## Differences with the Professional version

- The GNU samples the element with `nspace` points per direction and takes the volume-weighted fraction ever inside; the Professional tests the element nodes only, so a point that passes between the nodes excavates nothing and `nspace` has no effect: [GEOMETRY-MOVING-SAMPLING](../DIVERGENCES-PROFESSIONAL.md#geometry-moving-sampling).
- The GNU takes the parameter lengths of the manual; the Professional needs an extra value in the quadrilateral parameters and as many velocities as vertices times dimensions, and then gives wrong leave times: [GEOMETRY-MOVING-PARAMETERS](../DIVERGENCES-PROFESSIONAL.md#geometry-moving-parameters).
- The excavation runs in the GNU with threads; the Professional stops with a parallel-allocation error unless `processors_maximum -no` is given: [GEOMETRY-MOVING-THREADS](../DIVERGENCES-PROFESSIONAL.md#geometry-moving-threads).
- `control_geometry_moving` accepts only `-initialise`; the Professional accepts `-yes` without effect: [GEOMETRY-MOVING-CONTROL-VALUE](../DIVERGENCES-PROFESSIONAL.md#geometry-moving-control-value).

## See also

- [delete_factor_element_matrix_scaling](delete_factor_element_matrix_scaling.md)
- [geometry_options_2026](geometry_options_2026.md)
- [control_timestep](control_timestep.md)

## History

Implemented on 2026-11-08 (F5 T4 U8) against the Professional manual sections 6.533 to 6.538 and 6.135.
