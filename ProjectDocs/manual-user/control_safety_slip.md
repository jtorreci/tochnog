# control_safety_slip

Evaluates the slip surfaces of a control index and writes their safety factor.

**Status:** complete

## Description

`control_safety_slip` switches the slip-surface calculation of a control index on and sets how many refinement passes are done. At the end of every step of that index, after the post-processing records and before the prints of the step, `safety_slip()` in `safety_slip.cc` evaluates every active slip surface defined by the `safety_slip_*` records. The surface records have their own surface indices, independent of the control index of `control_safety_slip`; all active surface records are evaluated.

For one surface the safety factor is

```
Fs = sum_k A_k tau_mc_k / sum_k A_k |tau_k|
```

where the sum runs over the sample points k of the surface, A_k is the weight of point k, tau is the shear stress along the surface, and tau_mc = c - sigma_n tan(phi) with the cohesion c and the friction angle phi of the element group (Mohr-Coulomb parameters, phi in radians). sigma_n = n . sigma . n is the normal stress at the point and n the unit normal of the surface.

The stress at a sample point is the average, over the elements that contain the point, of the element nodal stresses `element_dof` interpolated in each element. A point outside the mesh, in an element without a Mohr-Coulomb record, or in tension (sigma_n > 0) does not count. A surface without counting points writes no result.

The surface types are the lines and circles `safety_slip_multi_linear`, `safety_slip_combined_linear`, `safety_slip_circle_grid_*` and `safety_slip_circle_line_*` in two space dimensions, and the ellipsoids and Surfer grids `safety_slip_ellipsoide` and `safety_slip_grd` in three space dimensions. The line and circle types are two-dimensional and are not evaluated in three dimensions; the ellipsoid and grid types need three dimensions.

Use it for slope stability and bearing capacity checks: the least favourable surface of every index is written to the `_result` record of its type.

## Syntax

```
control_safety_slip index switch
```

`control_safety_slip` is an INTEGER record of one value, as `db_records_initialize()` in `db_records.cc` defines it. The surfaces are defined by separate `safety_slip_*` records at their own surface indices; all active surface records are evaluated. See the notes.

## Parameters

| Parameter | Meaning |
|---|---|
| `index` | Control index in whose steps the surfaces are evaluated. |
| `switch` | `-no` switches the evaluation off. `-yes` does one pass. An integer N of 1 or more does N passes. 0 and negative numbers are an input error. |

## Example

```tochnog
(
Safety factor of a horizontal slip line in a uniform stress state.
)
echo -no
number_of_space_dimensions 2
materi_velocity
materi_displacement
materi_stress
materi_strain_elasti
end_initia
node 1 0 0
node 2 1 0
node 3 2 0
node 4 0 1
node 5 1 1
node 6 2 1
node 7 0 2
node 8 1 2
node 9 2 2
element 1 -quad4 1 2 5 4
element 2 -quad4 2 3 6 5
element 3 -quad4 4 5 8 7
element 4 -quad4 5 6 9 8
group_type 0 -materi
group_materi_memory 0 -total_linear
group_materi_elasti_young 0 1000.
group_materi_elasti_poisson 0 0.
group_materi_plasti_mohr_coul 0 0.5235987756 1. 0.
bounda_dof 0 1 -velx
bounda_time 0 0. 0. 1. 0. 2. 0.
bounda_dof 1 1 -vely
bounda_time 1 0. 0. 1. 0. 2. 0.
bounda_dof 2 2 -velx
bounda_time 2 0. 0. 1. -0.001 2. -0.001
bounda_dof 3 2 -vely
bounda_time 3 0. 0. 1. 0. 2. 0.
bounda_dof 4 3 -velx
bounda_time 4 0. 0. 1. -0.002 2. -0.002
bounda_dof 5 3 -vely
bounda_time 5 0. 0. 1. 0. 2. 0.
bounda_dof 6 4 -velx
bounda_time 6 0. 0. 1. 0.001 2. 0.001
bounda_dof 7 4 -vely
bounda_time 7 0. 0. 1. -0.001 2. -0.001
bounda_dof 8 6 -velx
bounda_time 8 0. 0. 1. -0.001 2. -0.001
bounda_dof 9 6 -vely
bounda_time 9 0. 0. 1. -0.001 2. -0.001
bounda_dof 10 7 -velx
bounda_time 10 0. 0. 1. 0.002 2. 0.002
bounda_dof 11 7 -vely
bounda_time 11 0. 0. 1. -0.002 2. -0.002
bounda_dof 12 8 -velx
bounda_time 12 0. 0. 1. 0.001 2. 0.001
bounda_dof 13 8 -vely
bounda_time 13 0. 0. 1. -0.002 2. -0.002
bounda_dof 14 9 -velx
bounda_time 14 0. 0. 1. 0. 2. 0.
bounda_dof 15 9 -vely
bounda_time 15 0. 0. 1. -0.002 2. -0.002
control_timestep 10 1. 1.
control_safety_slip 10 -yes
safety_slip_multi_linear 0 0.5 1. 1.5 1.
target_item 0 -safety_slip_multi_linear_result 0 4
target_value 0 3.154700538379 1.e-7
check_combination -no
end_data
```

The stress state is uniform: sigxx = sigyy = -1, sigxy = 0.5, c = 1 and phi = 30 degrees. Along the line y = 1, sigma_n = -1 and |tau| = 0.5, so the target checks Fs = (1 + tan 30 degrees)/0.5 = 3.1547005384 in the result record.

## Output

For every surface type the record `safety_slip_<type>_result` holds, at the index of the surface record, the parameters of the critical surface of that index and its safety factor as the last value.

`safety_slip_set_result` holds, at the index of `safety_slip_set`, the smallest safety factor over the indices of the set.

For every evaluated surface one index is written in the records `safety_slip_surface_factor`, `_areas`, `_stresses` (sigma_n and |tau| per point), `_stress_limit` (tau_mc per point), `_nodes` (coordinates), `_elements`, `_data_index`, `_data_name` and `_critical`. Without `safety_slip_set` the critical surface of every index is flagged in `safety_slip_surface_critical`; with sets only the critical surface of every set.

With `control_print_gid` the surfaces are written as an extra GiD mesh: `SafetySlip` with two-node line elements when a two-dimensional surface is present, and a three-node triangle mesh when a three-dimensional surface is present. A triangle-only mesh is named `SafetySlip`; it is named `SafetySlipTriangles` only when a line mesh also exists (`safety_slip_print_gid_mesh()`). Both meshes hold the nodal results `safety_factor`, `safety_factor_local` (tau_mc/|tau|), `safety_sign` (sigma_n) and `safety_sigt` (|tau|). `control_print_gid_safety_slip_critical index -yes` plots only the critical surfaces.

## Notes

The surface records are read by the `safety_slip_zone_*()` routines in `safety_slip.cc`. They have their own surface indices, independent of the control index of `control_safety_slip`, and every active surface record is evaluated:

| Record | Form |
|---|---|
| `safety_slip_multi_linear` | A polyline: `index x_0 y_0 x_1 y_1 ...`. With `safety_slip_multi_linear_n index m` the record holds the first and the last polyline of the same size, and m polylines are interpolated between them. `safety_slip_multi_linear_segment_n index n` gives the points per piece, default 10. |
| `safety_slip_combined_linear` | Independent pieces: `index x_0 y_0 x_1 y_1 x_2 y_2 x_3 y_3 ...`, a multiple of four values. `_n` and `_segment_n` as above. |
| `safety_slip_circle_grid_middle` | A circle: `index x y` or `index x_first y_first x_last y_last`. `_middle_n index n` puts n x n middles on the rectangle; `safety_slip_circle_grid_radius index r` or `r_first r_last` is required; `_radius_n index n`; `_segment_n index n`, default 90, at least 3. |
| `safety_slip_circle_line_middle` | The same records with `circle_line` in the name; `_middle_n index n` puts n middles on the line from the first to the last middle. |
| `safety_slip_ellipsoide` | `index xm ym zm b1x b1y b1z b2x b2y b2z a b c`, or 24 values for the first and the last ellipsoid with `safety_slip_ellipsoide_n index m`. `_segment_n index n`, default 90, at least 3. `safety_slip_ellipsoide_method index method` selects the slip direction. |
| `safety_slip_grd` | `index -yes` reads the Surfer ASCII grid `<index>.grd` of the working directory. `_segment_n index n`, default 10, at least 2. `safety_slip_grd_method index method` and `safety_slip_grd_method_direction index dx dy dz`. |
| `safety_slip_set` | `index index_0 index_1 ...`: the indices of the surface records that form a set. |

- Sample points: a line piece gets `segment_n` equidistant points with trapezoid weights; the pieces of a polyline do not share points. A circle gets `segment_n` points at the angles 0, 360/n, ... with weight 2 pi r / n. A grid part between four grid points gets n x n bilinear points, and an ellipsoid gets n x n angles theta and phi with the weight of its area element. The poles of an ellipsoid have zero area and count with sigma_n = 0, tau = 0 and limit c.
- Numbering: the surfaces of all types are numbered in the order of the types, in two dimensions circle grid, circle line, combined linear, multi linear, in three dimensions grid, ellipsoid, and within a type by index.
- Ellipsoid base: e1 is the normalized first base, e2 the second base orthogonalized to e1 and normalized, e3 = e1 x e2. The surface point at the angles theta and phi is r = (a sin theta cos phi, b sin theta sin phi, c cos theta) in that base. The method `-safety_slip_ellipsoide` (default) takes e1 projected on the tangent plane as the slip direction; `-materi_displacement`, `-materi_velocity` and `-materi_velocity_integrated` take the dof at the point projected on the tangent plane.
- Grid: the file holds the header DSAA, nx ny, xmin xmax, ymin ymax, zmin zmax and then z for all x of the first y, of the second y, and so on. The slip direction is `safety_slip_grd_method_direction` projected on the tangent plane (`-safety_slip_grd_direction`, default, which requires the direction record) or a dof as for the ellipsoid. A missing or malformed file stops the run with an error.
- With `safety_slip_ellipsoide_n` every one of the twelve parameters whose first and last value differ takes m values, all combinations, and every such parameter is also refined in the passes.
- Passes: with N passes every pass evaluates all surfaces. After a pass the zone of every index, its first and last line or its middles and radii, is replaced by the critical surface so far plus and minus half a step of every parameter, or a quarter of a step after the later passes, with the same number of variations. A grid surface is evaluated again in every pass. The surfaces of all passes are kept.
- With `safety_slip_set` only the critical surface of every set is flagged in `safety_slip_surface_critical`.
- Limits: at most 1000 surface zones, at most 10000 sample points per surface and at most 100000 variations for `safety_slip_ellipsoide_n`.
- A control index without the record evaluates nothing; `-no` turns the evaluation off.

## Differences with the Professional version

- `safety_slip_combined_linear_n` weights every piece with its own length in the GNU; the Professional gives every piece the weights of the first piece. Id: `SAFETY-SLIP-COMBINED-WEIGHTS`, see [DIVERGENCES-PROFESSIONAL.md](../DIVERGENCES-PROFESSIONAL.md).
- A set of `safety_slip_set` is the minimum over the surfaces of its indices, including index 0; the Professional writes no result for a set that holds index 0. Id: `SAFETY-SLIP-SET-INDEX-0`, see [DIVERGENCES-PROFESSIONAL.md](../DIVERGENCES-PROFESSIONAL.md).
- The GiD output uses the GNU layout: mesh `SafetySlip` or `SafetySlipTriangles` with nodal results instead of a mesh of the surface nodes with results at the Gauss points. Id: `SAFETY-SLIP-GID-FORMAT`, see [DIVERGENCES-PROFESSIONAL.md](../DIVERGENCES-PROFESSIONAL.md).
- The circle types are not evaluated in three space dimensions; the Professional evaluates them in the plane z = 0. Id: `SAFETY-SLIP-CIRCLE-3D`, see [DIVERGENCES-PROFESSIONAL.md](../DIVERGENCES-PROFESSIONAL.md).
- `safety_slip_ellipsoide_n` weights every ellipsoid with its own point weights in the GNU; the Professional gives every surface the weights of the first surface. Id: `SAFETY-SLIP-ELLIPSOIDE-WEIGHTS`, see [DIVERGENCES-PROFESSIONAL.md](../DIVERGENCES-PROFESSIONAL.md).
- `safety_slip_grd_method -materi_displacement` is accepted; the Professional refuses it. Id: `SAFETY-SLIP-GRD-METHOD`, see [DIVERGENCES-PROFESSIONAL.md](../DIVERGENCES-PROFESSIONAL.md).
- In the GiD mesh the elements of the `PostPoint` mesh are numbered after the slip surface elements, so every element number is unique; the Professional restarts the post point elements after the solid mesh and repeats numbers. Id: `POST-POINT-GID-ELEMENT-NUMBERS`, see [DIVERGENCES-PROFESSIONAL.md](../DIVERGENCES-PROFESSIONAL.md).

## See also

- [control_timestep](control_timestep.md)
- [post_point](post_point.md)
