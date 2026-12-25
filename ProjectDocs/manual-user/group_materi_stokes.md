# group_materi_stokes

Selects per element group whether the momentum convection is assembled, that is, whether the flow is a Stokes flow or a Navier-Stokes flow.

**Status:** complete

## Description

`group_materi_stokes` is a switch per element group that decides whether
the inertia of the flow is neglected. With `-yes` the convective term
`rho * v * grad(v)` of the momentum balance is left out, so the flow is a
Stokes flow; with `-no` the term is assembled and the flow is a
Navier-Stokes flow.

The record is read in `general()` (`general.cc`) for every element of the
group, together with the viscosity and the density of the group. The switch
only governs the convection of the velocity, that is, the momentum balance.
The other convected fields of the group, for example the stress and the
history variables, keep their convection when the analysis runs with
`convection_apply -yes`.

Use the switch for slow flows of very viscous fluids and creeping solids,
where the inertia of the flow does not matter. Leaving out the quadratic
term also makes the analysis easier to converge.

The group must be a material group, and the analysis must use a velocity
formulation: `materi_velocity` in the initialization part. The record has
no effect unless the convection is active, that is, unless
`convection_apply -yes` (or `control_convection_apply -yes`) is given and
the mesh is not moving with the material.

## Syntax

```
group_materi_stokes <index> <switch>
```

## Parameters

| Parameter | Meaning |
|---|---|
| `index` | Element group index. The group must exist and be a material group. |
| `switch` | `-yes` for a Stokes flow (no momentum convection) or `-no` for a Navier-Stokes flow (momentum convection when the convection is active). |

When the record is absent for a group, the switch is `-yes`, so the flow of
that group is a Stokes flow. A flow that needs the momentum convection
therefore needs an explicit `group_materi_stokes <index> -no`.

## Example

A channel flow on a mesh that is fixed in space, with the convection of the
material active and the inertia of the flow neglected:

```tochnog
echo -no
number_of_space_dimensions 2
materi_velocity
materi_stress
end_initia
mesh -fixed_in_space -fixed_in_space
inertia_apply -no
convection_apply -yes
convection_stabilization -yes
node 0 0. 0.
node 1 2. 0.
node 2 5. 0.
node 3 -3. 0.5
node 4 0. 0.5
node 5 2. 0.5
node 6 5. 0.5
node 7 -3. 1.0
node 8 0. 1.0
node 9 2. 1.0
node 10 5. 1.0
element 0 -quad4 0 1 4 5
element 1 -quad4 1 2 5 6
element 2 -quad4 3 4 7 8
element 3 -quad4 4 5 8 9
element 4 -quad4 5 6 9 10
start_define
  lower_horizontal_edge   geometry_line 1
end_define
start_define
  upper_horizontal_edge   geometry_line 2
end_define
start_define
  middle_horizontal_edge  geometry_line 3
end_define
start_define
  left_vertical_edge      geometry_line 4
end_define
start_define
  middle_vertical_edge    geometry_line 5
end_define
start_define
  right_vertical_edge     geometry_line 6
end_define
start_define
  prescribed_edges        geometry_set  1
end_define
lower_horizontal_edge    0.0 0.0   5.0 0.0  0.01
upper_horizontal_edge   -3.0 1.0   5.0 1.0  0.01
middle_horizontal_edge  -3.0 0.5   0.0 0.5  0.01
left_vertical_edge      -3.0 0.5  -3.0 1.0  0.01
middle_vertical_edge     0.0 0.0   0.0 0.5  0.01
right_vertical_edge     5.0 0.0   5.0 1.0  0.01
prescribed_edges  -lower_horizontal_edge -upper_horizontal_edge -middle_horizontal_edge -left_vertical_edge -middle_vertical_edge
geometry_factor 4  0. 1. 0.
bounda_dof 0  -prescribed_edges -velx -vely
bounda_time 0  0. 0. 1.e2 0.
bounda_dof 1  -left_vertical_edge -velx
bounda_time 1  0. 1. 1.e2 1.
bounda_dof 2  -right_vertical_edge -vely
bounda_time 2  0. 0. 1.e2 0.
group_type 0 -materi
group_materi_density 0  1.
group_materi_viscosity 0  1.e-2
group_materi_elasti_compressibility 0  1.e-2
group_materi_memory 0  -updated_linear
post_point 1   0.8 0.1
control_mesh_refine_globally 2  -p_refinement
control_mesh_refine_globally 3  -h_refinement
control_mesh_refine_globally 4  -h_refinement
control_timestep 10  0.01 1.
control_print 10  -time_current -post_point_dof
end_data
```

The post point prints the horizontal velocity of the channel, which is
0.144159 for the Stokes flow of this model. With
`group_materi_stokes 0 -no` added to the input, the momentum convection is
assembled and the same post point prints -0.0570386.

## Differences with the Professional version

- The index of the record is read per element group in the GNU, as the
  manual describes. The Professional uses the value of index 0 for every
  element group and ignores the other indices: a group with `-no` that
  holds the post point gives a horizontal velocity of 0.124105 in the GNU
  and 0.1465713 (the result of the all `-yes` run) in the Professional.
  With one group, or with the same switch in every group, the two programs
  agree. See the `STOKES-IDX` row of
  [DIVERGENCES-PROFESSIONAL.md](../DIVERGENCES-PROFESSIONAL.md).
- Stokes flow on a mesh that is fixed in space: the velocity of the
  Professional differs from its own run without convection, while the
  velocity of the GNU does not. The mechanism in the Professional is not
  identified. See the `C72` row of
  [DIVERGENCES-PROFESSIONAL.md](../DIVERGENCES-PROFESSIONAL.md).

## See also

- [group_materi_viscosity](group_materi_viscosity.md)
- [convection_apply](convection_apply.md)
- [inertia_apply](inertia_apply.md)
