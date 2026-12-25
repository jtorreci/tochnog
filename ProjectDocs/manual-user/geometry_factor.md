# geometry_factor

Scales the prescribed value of a boundary condition or load along a geometry entity by a position-dependent factor.

**Status:** Professional alias

## Description

`geometry_factor` is the Professional spelling of the GNU record `geometry_bounda_factor`; both names select the same record, and the GNU name keeps working. The record gives weighting factors for a geometry entity of the same index. Where a `bounda_dof` or `bounda_force` record acts on that geometry entity, the prescribed value is multiplied by the factor at the projection of the node on the entity. This makes it possible to prescribe a value that varies along a line or over a triangle, such as a linearly varying temperature or a triangular load.

The factor is evaluated with the local coordinate of the projection of the node on the entity, not with the global coordinates. The records `geometry_bounda_sine_x`, `_y` and `_z` multiply the same factor.

## Syntax

```
geometry_factor index factor_0 factor_1
geometry_factor index factor_0 factor_1 factor_2
```

## Parameters

| Parameter | Meaning |
|---|---|
| `index` | Integer geometry index: the same index as the geometry entity to which the factor applies. |
| `factor_n` | Real weighting factors, in the node or corner order of the entity. |

The meaning and the number of the factors depend on the geometry entity with the same index:

| Entity | Values | Factor |
|---|---|---|
| `-geometry_line` | 2 | linear: `factor_0` at the start and `factor_1` at the end of the line; `factor_0*(1-xi) + factor_1*xi` |
| `-geometry_line` | 3 | quadratic through `factor_0` at the start, `factor_1` in the middle and `factor_2` at the end |
| `-geometry_triangle` | 3 | linear over the triangle: `factor_0*l0 + factor_1*l1 + factor_2*l2` with the corner coordinates `l0`, `l1`, `l2` |
| other entities | none | No working factor interpolation is implemented. |

- The record is a variable-length real record of at most three values (`db_records.cc`); it is only accepted in a two- or three-dimensional model.
- `xi` is the local line coordinate of the projection of the node, 0 at the first point and 1 at the second point of the line. The quadratic form uses `t = 2*xi - 1` and `factor_0*0.5*(t*t-t) + factor_1*(1-t*t) + factor_2*0.5*(t*t+t)`.
- A line factor with a number of values other than 2 or 3 stops the run with an assertion failure; a triangle factor must have exactly 3 values, otherwise the run stops with a data error for `geometry_bounda_factor`.
- A `-geometry_quadrilateral` cannot carry a factor in this version: the code expects four corner values but the record holds at most three, so the run stops with `Length too small of : geometry_bounda_factor` (four values) or with a data error for `geometry_bounda_factor` (another count).

## Example

```tochnog
echo -no
number_of_space_dimensions 2
materi_velocity
materi_displacement
materi_stress
condif_temperature
end_initia
node 1 0. 0.
node 2 1. 0.
node 3 1. 1.
node 4 0. 1.
node 5 2. 0.
node 6 2. 1.
element 1 -quad4 1 2 3 4
element 2 -quad4 2 5 6 3
group_type 0 -materi -condif
group_materi_elasti_young 0 1000.
group_materi_elasti_poisson 0 0.
group_condif_density 0 1.
group_condif_capacity 0 1.
group_condif_conductivity 0 1.
geometry_line 1 0. 1. 2. 1. 1.e-6
geometry_factor 1 1. 4.
bounda_dof 0 -geometry_line 1 -temp
bounda_time 0 0. 20. 100. 20.
control_timestep 0 1. 1.
end_data
```

The line along y = 1 runs from x = 0 to x = 2 with factors 1 and 4. The temperature 20 is multiplied by the linear factor: node 4 at x = 0 gets 20, node 3 at x = 1 gets 50 and node 6 at x = 2 gets 80.

## Notes

- The name translation is made in `db_number()` in `database.cc`, which maps `geometry_factor` to the record `geometry_bounda_factor` (`GEOMETRY_BOUNDA_FACTOR` in `db_records.cc`).
- The factor is computed in `geometry()` in `geometry.cc` and returned to the caller. `bounda()` in `bounda.cc` multiplies the prescribed value of `bounda_dof` and the load of `bounda_force` by it; the other callers of `geometry()` ignore the factor.
- The record `control_mesh_delete_geometry_factor` is a different record for the weighting of element deletion and is not covered by this alias.
- The sine records `geometry_bounda_sine_x`, `geometry_bounda_sine_y` and `geometry_bounda_sine_z` multiply the same factor.

## Differences with the Professional version

None known.

## See also

- [bounda_dof](bounda_dof.md)
- [geometry_options_2026](geometry_options_2026.md)
- [delete_factor_element_matrix_scaling](delete_factor_element_matrix_scaling.md)

## History

The alias was added on 2026-09-01 to read Professional input files unchanged; the factor itself was already read by `geometry()`.
