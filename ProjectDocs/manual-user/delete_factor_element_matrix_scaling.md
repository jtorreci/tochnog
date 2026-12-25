# delete_factor_element_matrix_scaling

How a partly deleted element contributes to the system: it applies its frozen released load, scaled by its delete factor, and no stiffness.

**Status:** complete

## Description

A slowly deleted element is not removed from the mesh at once. It keeps an `element_delete_factor` between 0 and 1 and contributes to the equilibrium only through the internal force it released when it was first marked: that frozen released load is scaled by the factor and applied as a nodal load. Its stiffness matrix and its lumped nodal weight are zero, so the element does not respond to further deformation and it does not enter the nodal stress and kappa recovery.

There is no input record named `delete_factor_element_matrix_scaling`. The behaviour belongs to the element record `element_delete_factor` and is reached through:

- `control_mesh_delete_geometry index -geometry_xxx gindex` with `control_mesh_delete_geometry_factor index factor_0 factor_1`: `delete_geom()` in `delete.cc` gives the elements inside the geometry a delete factor that falls linearly from 1 - `factor_0` at the start of the time interval to 1 - `factor_1` at its end. The default factors are 0 and 1, so the factor falls from 1 to 0 over the interval and the element is removed at its end. With `control_mesh_delete_geometry_direct index -yes` the elements are removed at once; a factor record is then not used.
- `group_materi_failure_crunching`, `group_materi_failure_void_fraction` and the other `group_materi_failure_*` records (`index threshold delete_time`): `failure()` in `failure.cc` records `element_delete_times` when the criterion is exceeded and ramps the delete factor from 1 to 0 over `delete_time`. When that time has passed, the element is removed with `delete_element()`.
- `geometry_moving`: the factor is 1 minus the excavated part of the element (`geometry_moving.cc`).
- `control_mesh_delete_geometry_stop index -yes` removes the delete factor and the frozen load, so the element resumes normal assembly; see [control_mesh_delete_geometry_stop](control_mesh_delete_geometry_stop.md).

The element routines are in `elem()` (`elem.cc`); the stiff-less nodal equations are handled in `solve()` (`so.cc`).

## Syntax

```
control_mesh_delete_geometry index -geometry_xxx gindex
control_mesh_delete_geometry_factor index factor_0 factor_1
control_mesh_delete_geometry_direct index -no
group_materi_failure_crunching index threshold delete_time
```

`element_delete_factor` is a DOUBLE PRECISION record of one value, data class ELEMENT; `element_rhside_delete` is a DOUBLE PRECISION record of variable length for the frozen released load, and `element_delete_times` a DOUBLE PRECISION record of two values (the time the failure was detected and the end of its deletion time); see `db_records_initialize()` in `db_records.cc`. All three are written by the program, not by the input.

## Parameters

| Parameter | Meaning |
|---|---|
| `index` | Control index of `control_mesh_delete_geometry`, or element group of a failure record. |
| `-geometry_xxx gindex` | Geometry entity of `control_mesh_delete_geometry`; the elements inside it are deleted. |
| `factor_0` | Deleted fraction at the start of the time steps. Default 0. |
| `factor_1` | Deleted fraction at the end of the time steps. Default 1. |
| `threshold` | Failure criterion value of a `group_materi_failure_*` record. |
| `delete_time` | Time over which a failed element is deleted. |

## Example

```tochnog
(
Two blocks; the right one is deleted by 40 percent over the steps and
keeps contributing only its frozen released load.
)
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
group_materi_memory 0 -total_linear
group_materi_elasti_young 0 1000.
group_materi_elasti_poisson 0 0.3
group_materi_density 0 2.
force_gravity 0 -10.
geometry_line 1 0 0 0 1 0.01
bounda_dof 0 -geometry_line 1 -velx -vely
geometry_quadrilateral 7 0.9 -0.01 2.01 -0.01 1.9 1.01 2.01 1.01 0.01
control_timestep 0 0.1 0.4
control_mesh_delete_geometry 0 -geometry_quadrilateral 7
control_mesh_delete_geometry_method 0 -all
control_mesh_delete_geometry_factor 0 0.2 0.6
control_mesh_delete_geometry_direct 0 -no
end_data
```

The right element is in the geometry. Its delete factor ends at 0.4; nodes 3 and 6, which lie only in that element, lose their stiffness and move under the released load. Look at the displacement of nodes 3 and 6 against a run without the delete records.

## Notes

- The frozen released load is computed once. On the first iteration in which the delete factor is active, `elem()` evaluates the element in the state at the start of the step (the new velocity of the element nodes is set to zero) and stores the internal force in `element_rhside_delete`; the integration-point state of the element stays at that value. On the following iterations the stored load is reused and scaled by the delete factor.
- Because the frozen load is a constant, the element must not keep a stiffness in the solve: a residual stiffness would respond to the strain while the internal force is frozen, which breaks the one-pass Newton cancellation of the staggered solve. `elem()` therefore sets the element matrix to zero and the lumped nodal weight `element_lhside` to zero; the stress and kappa slots of the right-hand side and of the lumped weight are zeroed as well, so the element contributes to neither the numerator nor the denominator of the absolute nodal recovery.
- A node that lies only in deleted elements has no stiffness. `solve()` replaces its diagonal by the time increment when the diagonal is below EPS_MAT, and marks the equation. The first iteration of a step does not change a marked dof; the first step of a control index that follows a solved control index starts its velocity dof again from zero; the second iteration of the step that freezes the released load does not change it either. In the other iterations the dof changes by `load / dt`.
- The default number of equilibrium iterations is 3 for a control index with `control_mesh_delete_geometry`, as in the Professional; see [control_timestep](control_timestep.md).
- For non-conforming interfaces (MPC ties) the released stress of a slave node is redistributed to its masters by the tie elimination in the same solve.
- The stress of a node that belongs only to deleted elements keeps the value it had when the element was deleted; a node shared with a surviving element takes the stress of the surviving element.
- `control_mesh_delete_geometry_method` selects when an element counts as inside the geometry; see [element_geometry_selection](element_geometry_selection.md).

## Differences with the Professional version

- The release of a partly deleted element, its zero stiffness and the stiff-less node rule follow the Professional version. Two related inputs differ: the default projection of a circle geometry in `control_mesh_delete_geometry` (id `DELETE-PROJECTION-TYPE`) and the excavated part computed by `geometry_moving` (id `GEOMETRY-MOVING-SAMPLING`) delete different amounts in some models. See [DIVERGENCES-PROFESSIONAL.md](../DIVERGENCES-PROFESSIONAL.md).

## See also

- [control_mesh_delete_geometry_stop](control_mesh_delete_geometry_stop.md)
- [element_geometry_selection](element_geometry_selection.md)
- [geometry_moving](geometry_moving.md)
- [control_timestep](control_timestep.md)
- [solver_matrix_symmetric](solver_matrix_symmetric.md)

## History

- The released load and the stiff-less node rule were aligned with the Professional version.
