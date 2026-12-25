# support_edge_normal

Supports the sides of elements on a distributed elastic foundation, with a normal and a tangential stiffness.

**Status:** complete

## Description

`support_edge_normal` is a distributed support along the side of an element, a Winkler foundation: springs that connect every point of the side to fixed ground. `stiffness_normal` is the stiffness per unit length of the side in 2D and per unit area of the face in 3D, and `stiffness_tangential` is the tangential stiffness. The side can be a 2D edge of any element of the mesh and in 3D the face of a solid element.

The support force follows from the total displacements of the nodes of the side and is applied as a consistent nodal force. With `n` the outward normal of the side, a normal displacement `u_n = u . n` of a node along `n` compresses the support, and the support pushes the node back along `-n`; the tangential displacement is resisted as well. The consistent stiffness of the side also enters the element matrix, so that the iteration is stable and a body that rests on the support does not keep a free rigid mode.

Typical uses are a shallow foundation on an elastic subsoil, a tunnel lining on springs, and an absorbing boundary with dampers.

The record family is implemented as one type of the side-integral machinery of `area()` in `area.cc`. The main record is `SUPPORT_EDGE_NORMAL` in `db_records.cc`; every `support_edge_normal_*` record of this program is read there, and no record of the family is accepted without being used.

## Syntax

```
support_edge_normal <index> <stiffness_normal> <stiffness_tangential>
support_edge_normal_geometry <index> <node_1> <node_2> ...
support_edge_normal_geometry <index> <geometry_entity> <geometry_index>
```

The index ties every record of the support together. The second form of `support_edge_normal_geometry` selects the nodes by a geometry record, for example `-geometry_line 1`.

## Parameters

| Parameter | Meaning |
|---|---|
| `index` | Number of the support. All `support_edge_normal_*` records of one support carry the same index. |
| `stiffness_normal` | Normal stiffness per unit length (2D) or per unit area (3D). |
| `stiffness_tangential` | Tangential stiffness per unit length or area. |

The record `support_edge_normal_geometry` is required. It lists the nodes of the supported side, or gives the geometry entity and its index (`db_records.cc` makes the two records require each other). The other records of the family are restrictions on top of it; when several are given, all must hold:

| Record | Meaning |
|---|---|
| `support_edge_normal_element <index> <element> ...` | Only these elements. |
| `support_edge_normal_element_group <index> <group> ...` | Only elements of these element groups. |
| `support_edge_normal_element_side <index> <element> <side> ...` | Only these element sides, as pairs of an element number and a side number. The side numbers are those of the side table of the element and start at 1. |
| `support_edge_normal_node <index> <node> ...` | Only these nodes. A side is loaded only when all its nodes are in the list. |
| `support_edge_normal_element_node <index> <element> <local node> ...` | Only that element, and inside it the local node numbers given after the element number. The local node numbers count from 0, as in the element connectivity. |

Optional records of the same support:

| Record | Meaning |
|---|---|
| `support_edge_normal_damping <index> <c_n> <c_t>` | Viscous damper on the support: normal and tangential coefficient. |
| `support_edge_normal_damping_automatic <index> <switch>` | `-yes` computes the damping coefficients from the material of the supported element group. |
| `support_edge_normal_damping_automatic_apparent <index> <switch>` | As `_automatic`, with the apparent modulus from the current nodal stress and strain. |
| `support_edge_normal_density <index> <d_n> <d_t>` | Distributed mass of the support, normal and tangential. |
| `support_edge_normal_factor <index> <a_0> <a_1> ...` | Spatial factor of the stiffnesses only, the same helper as `force_factor`. |
| `support_edge_normal_force_initial <index> <a_0> <a_1>` | Preload of the support, `a_0 + a_1 * y` in 2D and `a_0 + a_1 * z` in 3D. |
| `support_edge_normal_time <index> <t_1> <f_1> <t_2> <f_2> ...` | Time diagram that multiplies the support force, in the format of `force_time`. |
| `support_edge_normal_plasti_tension <index> <switch>` | `-yes` opens the support when it is in tension: all forces of the side become zero. |
| `support_edge_normal_plasti_tension_double <index> <value>` | Maximum tensile force of the support. |
| `support_edge_normal_plasti_compression <index> <value> <factor>` | Compression floor and a factor on the tangential force. |
| `support_edge_normal_plasti_friction <index> <cohesion> <mu>` | Coulomb limit `cohesion + mu * |S|` on the tangential force. |
| `support_edge_normal_plasti_residual_stiffness <index> <factor>` | Fraction of the elastic stiffness added to the matrix for stability. |

The control records:

| Record | Meaning |
|---|---|
| `control_support_edge_normal_damping_apply <control index> <switch>` | `-no` neglects the damping records of the support. Default `-yes`. |
| `control_support_edge_normal_stiffness_freeze <control index> <switch>` | `-yes` freezes the stiffness forces of the supports at the end of the control index; `-no` releases them at the end of its index. |

## Example

A column of one `-quad4` element of unit size stands on a support of normal stiffness 500 along its bottom edge. The top nodes are loaded with 0.5 each downward:

```tochnog
echo -no
number_of_space_dimensions 2
derivatives
materi_velocity
materi_velocity_integrated
materi_displacement
materi_strain_total
materi_stress
end_initia
options_mesh -fixed_in_space -fixed_in_space
options_convection -no
options_inertia -no
node 1  0. 0.
node 2  1. 0.
node 3  0. 1.
node 4  1. 1.
element 1  -quad4 1 2 3 4
group_type 0  -materi
group_materi_elasti_young 0  1000.
group_materi_elasti_poisson 0  0.
group_materi_memory 0  -total_linear
node_support_edge_normal_force 1  0. 0.
node_support_edge_normal_force 2  0. 0.
support_edge_normal 1  500. 0.
support_edge_normal_geometry 1  1 2
support_edge_normal_element_side 1  1 1
bounda_dof 0  1 -velx
bounda_dof 1  2 -velx
bounda_time 0  0. 0. 100. 0.
bounda_time 1  0. 0. 100. 0.
bounda_force 2  3 -vely
bounda_force 3  4 -vely
bounda_time 2  0. -0.5 100. -0.5
bounda_time 3  0. -0.5 100. -0.5
control_timestep 1  1. 1.0
end_data
```

The top nodes move down by `F*L/(E*A) + F/(k*L)` = 1/1000 + 1/500 = 3.e-3, and `node_support_edge_normal_force` at both bottom nodes is `0 0.5` in the database: each support node carries half of the total load of 1.

## Output

Both output records must be declared in the input, one record per node:

- `node_support_edge_normal_force <node> <fx> <fy> [<fz>]`: the consistent nodal support force of the node, summed over the elements that share it. The program zeroes it before every assembly by `element_loop()` in `elem.cc` and fills it in `area()`; the last assembly of the time step is the value in the database. It is filled also with more than one thread.
- `node_support_edge_normal_plasti_tension_status <node> <value>`: `0` when the support of the node is closed, `1` when the tension gap of `support_edge_normal_plasti_tension -yes` opened at the node.

## Notes

- The model needs `materi_displacement`: the support force is computed from the total displacements. Without it the run stops with `Error: support_edge_normal needs materi_displacement (the support force is computed from total displacements)` from `area()` in `area.cc`.
- The force of a node of the side is `w * A * f` with `w * A` the line or area weight of the node, `S = k_n u_n + c_n v_n + d_n a_n + f0` positive in compression, the normal part `-S * n`, and the tangential part from the tangential displacement, velocity and acceleration with the tangential coefficients. The velocity is the unknown of the solve, so the matrix receives the consistent stiffness `dt * integral( k_n n n + k_t (I - n n) ) N_i N_j`, the damper `c` and the mass `d / dt`.
- The automatic damping coefficients are `c_n = sqrt(rho * Eoed)` and `c_t = 0.25 * sqrt(rho * G)` with `Eoed = (1 - nu) E / ((1 + nu)(1 - 2 nu))` and `G = E / (2 (1 + nu))`, from the material of the element group. The record needs `group_materi_density` greater than zero on that group; the program warns and applies no damping otherwise. The `_apparent` variant replaces `E` by the current nodal stress over strain along the last axis when that value is positive and below `E`.
- `support_edge_normal_factor` scales the stiffnesses only, not the force and not the damper and mass. The time diagram `support_edge_normal_time` multiplies the total support force.
- `support_edge_normal_plasti_residual_stiffness`: the factor is in [0,1] and adds that fraction of the elastic stiffness to the matrix. When the record is absent no extra stiffness is added. The two values of `support_edge_normal_plasti_friction` are cohesion first and friction coefficient second; the record of the slide family, [slide_plasti_friction](slide_plasti_friction.md), takes the friction angle first and the cohesion second.
- `control_support_edge_normal_stiffness_freeze`: a `-yes` at control index `i` has no effect during index `i`; at the end of index `i` the current displacements are captured and the following indices use the stiffness forces of that captured state instead of `k u`, while the damper and the mass stay active. A later `-yes` captures again, `-no` releases the forces at the end of its own index, and a record at index 0 captures before the first time step. The record needs `materi_displacement`.

## Differences with the Professional version

- `control_support_edge_normal_stiffness_freeze` with `-no`: the GNU program releases the frozen stiffness forces at the end of the `-no` index, while the Professional ignores `-no` and keeps them frozen until a later `-yes`. The difference is recorded as `SUPPORT-FREEZE-NO` in [DIVERGENCES-PROFESSIONAL.md](../DIVERGENCES-PROFESSIONAL.md). The other cases of the freeze record agree with the Professional.

## See also

- [bounda_dof](bounda_dof.md)
- [force_point](force_point.md)
- [slide_plasti_friction](slide_plasti_friction.md)

## History

The stiffness records and their companions came first, then the damping, mass, factor, preload and time records, then the plasticity records and the two control records. The forces are accumulated also when the calculation runs on more than one thread.
