# element_intpnt_records

Shows, for every element, the integration rule that the calculation uses, the interpolation values at its integration points and the point values of the unknowns.

**Status:** complete

## Description

Tochnog chooses the integration rule of an element from the element type, from `group_integration_method` and `group_integration_points` of its group, and in some cases from the geometry of the element. `element_intpnt_records` is the group of print records that shows the rule that the calculation actually uses, and the values that follow from it.

They are useful for two things: to check which rule an element received, and to interpolate nodal values to the integration points in a post-processing script, with the shape function values that the program itself used.

The records are written in every run, for every element, and there is no switch to turn them off. They are print records: the program fills them before every element loop of a time step (`iteration_start()` in `top.cc`) and again before the database is printed (`print_database()` in `print_db.cc`), and values given in the input file are overwritten. The routine that fills them is `element_intpnt_set()` in `polynom.cc`; the record definitions are in `db_records.cc`.

## Syntax

```
element_intpnt_method <element> <method>
element_intpnt_npoint <element> <npoint>
element_intpnt_iso_coord <element> <xi_1> <eta_1> <zeta_1> ...
element_intpnt_h <element> <h_1(p1)> ... <h_nnol(p1)> ...
element_intpnt_coord <element> <x_1> <y_1> <z_1> ...
element_intpnt_detf <element> <detf_1> <detf_2> ...
element_intpnt_dof_average <element> <u_1> ... <u_n>
```

All seven records are indexed by an element number. Six of them are filled point by point: all the values of the first integration point, then those of the second one, and so on. The two integer records, `element_intpnt_method` and `element_intpnt_npoint`, hold one value.

## Parameters

| Parameter | Meaning |
|---|---|
| `element_intpnt_method` | The integration method: `-gauss`, `-lobatto` or `-reduced` for the bar, quadrilateral and hexahedron elements, and for interface elements with a line or quadrilateral rule; the integer `0` for triangles, tetrahedra, prisms and the interface rules that are not a tensor product. |
| `element_intpnt_npoint` | The number of integration points of the element. |
| `element_intpnt_iso_coord` | Per point the isoparametric coordinates: `ndim` values. Bar, quadrilateral and hexahedron points are tensor points with `xi` as the fastest index. Triangles hold the area coordinates, tetrahedra three area coordinates, prisms two area coordinates and a coordinate along the prism axis. Interface elements hold the points of the side: `(xi, 0)` in 2D and `(xi, eta, 0)` in 3D, with `xi` fastest. |
| `element_intpnt_h` | Per point the value of the interpolation polynomial of every node of the element, in the node order of the element: `nnol` values. |
| `element_intpnt_coord` | Per point the physical coordinates: the sum of the interpolation values times the node coordinates, `ndim` values. |
| `element_intpnt_detf` | Per point the linear volume ratio of the displacement, `1 + div u`, plus `u_r / r` in an axisymmetric group. It is 1 in a group without `materi_displacement`. It is not written for interface elements. |
| `element_intpnt_dof_average` | The plain mean of [element_intpnt_dof](element_intpnt_dof.md) over the integration points, one value per unknown. The mean is not weighted by the volume of the point. It is zero for an element that has no `element_intpnt_dof` record. |

## Example

One unit `-quad4` element in plane elasticity with the `-reduced` rule. The reduced rule of this element sits at isoparametric coordinates plus and minus 0.1 instead of the Gauss points plus and minus 0.57735, and the records show it.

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
group_materi_memory 0 -total_linear
group_materi_elasti_young 0 1000.
group_materi_elasti_poisson 0 0.3
group_integration_method 0 -reduced
bounda_dof 0 1 -velx -vely
bounda_dof 2 2 -velx -vely
bounda_dof 3 3 -velx -vely
bounda_dof 1 4 -velx
bounda_time 1 0.01
control_timestep 0 1. 1.
end_data
```

Look at the `element_intpnt_*` lines of the `.dbs` file:

```
element_intpnt_method  1  -reduced
element_intpnt_npoint  1  4
element_intpnt_iso_coord  1  -0.1 -0.1 0.1 -0.1 -0.1 0.1 0.1 0.1
element_intpnt_h  1  0.3025 0.2475 0.2475 0.2025 0.2475 0.3025 0.2025 0.2475 0.2475 0.2025 0.3025 0.2475 0.2025 0.2475 0.2475 0.3025
element_intpnt_coord  1  0.45 0.45 0.55 0.45 0.45 0.55 0.55 0.55
element_intpnt_detf  1  1.00202475248 1.00147469747 1.00302475248 1.00247469747
element_intpnt_dof_average  1  0.0025 -0.00137513751375 0 0 5.14407209952 0.865278835576 0 -0.817677921638 0 1.29791825336
```

## Output

- The four rule records (`element_intpnt_method`, `element_intpnt_npoint`, `element_intpnt_iso_coord`, `element_intpnt_h`) are written for every isoparametric element and every interface element of the mesh.
- The three value records (`element_intpnt_coord`, `element_intpnt_detf`, `element_intpnt_dof_average`) are written only when the calculation has unknowns. A calculation without a material or conduction unknown keeps the four rule records and gets no value record.
- Truss, beam, spring and contact spring elements get no record. Elements of a `-empty` group (`group_type -empty`) get no record either.
- Interface elements get one point per facing node pair, with the interpolation value 1/2 on both nodes of the pair. The `-prism12` interface is the exception: it uses the 7 points of the triangle rule with the values of the `-tria6` shape functions halved.
- `element_intpnt_h` is a variable length record: an element with many points and many nodes, such as a `-hex27` with 729 values, is written in full.

## Notes

- The records are written before the element loop, after the mesh operations of the step, so they show the rule of the mesh of that step. A mesh operation inside a run, such as `control_mesh_duplicate_element_group`, is reflected in the records of the next element loop, and `element_intpnt_detf` and `element_intpnt_dof_average` show the state that is printed when the database is printed.
- `element_intpnt_detf` is the linear volume ratio of the displacement, not the exact Jacobian determinant of a large deformation.
- The values of `element_intpnt_h` follow the node order of the `element` record, so a post-processing script can pair them with the node coordinates of that record.
- `element_intpnt_coord`, `element_intpnt_detf` and `element_intpnt_dof_average` follow the Professional, and no difference row covers them.

## Differences with the Professional version

- `element_intpnt_h`, `element_intpnt_iso_coord` and the other rule records show the rule of this program, so the known rule divergences appear in them: the interior points of a `-prism6` triangle (row `C75`) and the default factor 10 of `group_integration_method -reduced`, where the Professional puts the points at the nodes (row `C80`).
- `control_mesh_duplicate_element_group` and `control_mesh_mirror` of a `-hex27`: this program copies the element and all its records, including the 729 values of `element_intpnt_h`; the Professional stops with `assertion failed` (row `HEX27-COPY-ASSERT`).
- Right after `control_mesh_duplicate_element_group` this program prints the rule of the new group at once, which is the rule the copy is integrated with in the next step; the Professional prints the copied records of the source element until that step (row `INTPNT-DUPLICATE-PRINT`).

## See also

- [element_intpnt_dof](element_intpnt_dof.md)
- [group_interface](group_interface.md)
- [element_normal](element_normal.md)
