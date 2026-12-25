# group_interface

Marks an element group as interface elements: elements whose strain is the relative displacement of two facing sides.

**Status:** complete

## Description

An interface element models a joint, a contact surface or a discontinuity between two blocks of material: between a pile and the soil, between two parts of a dam, or along a fault. Its strain is not a gradient of a field. It is the relative displacement of two sides that face each other, side 1 and side 2, so the element is thin or has no thickness at all and its two sides carry the same nodes only when they coincide.

`group_interface` marks an element group as an interface group. Put it in the data part, next to `group_type`, and give it the value `-yes`. Every element of a marked group is then calculated as an interface element. The element loop tests whether the record exists, so `-yes` is the value to write.

An interface element works in a local frame: a normal `n` that points from side 1 towards side 2, a first tangential direction `t1` and a second tangential direction `t2`. A compression therefore gives a negative normal strain, and the normal stress is negative under compression. The frame of every integration point is reported in [element_interface_intpnt_direction](element_interface_intpnt_direction.md).

The behaviour of the interface is set by records of the same group:

- `group_interface_materi_elasti_stiffness kn kt,first kt,second` gives the elastic penalty stiffness. The normal stress is `kn` times the normal strain and the shear stress is `kt` times the relative tangential displacement. In 2D the record may hold two values, `kn` and `kt,first`; in 3D it holds `kn`, `kt,first` and `kt,second`. An interface group without this record has no mechanical stiffness: that is what an interface group that only carries a conduction or a ground flow coupling needs.
- `group_interface_gap gap`: initial distance between the two sides. The interface is closed, and builds stress, while the accumulated normal strain is at or below the gap; above the gap it is open and has no stress at all. The default gap is 0, which means that an interface that is pulled apart opens. A negative gap is a physical gap: the interface stays open until the compression exceeds the absolute value of the gap. The comparison uses a tolerance of 1e-12, so the round-off normal strain of a sheared interface does not open it. `interface_gap_apply -no` ([interface_gap_apply](interface_gap_apply.md)) ignores every `group_interface_gap` record.
- `group_interface_materi_residual_stiffness factor`: fraction of the elastic stiffness that stays in the element matrix while the interface is open, so that the system stays regular. The default is 0.01.
- `group_interface_materi_plasti_tension_direct limit`: opens the interface in traction when the total normal force exceeds the limit. An interface opened by the tension limit has no normal and no shear stress.
- `group_interface_materi_plasti_mohr_coul_direct phi c phi_flow`: cumulative Mohr-Coulomb friction, with the friction angle and the dilatancy angle in radians. The record itself activates the law, so `phi` 0 and `c` 0 give a frictionless interface. The tangential force is limited to the absolute value of `c + Fn tan(phi)`, where `Fn` is the total normal force, positive under compression. A plastic slip opens the interface by the dilatancy angle. `plasti_apply -no` switches the law off and leaves the interface elastic.
- `group_interface_materi_memory`: `-updated_linear`, the default, takes the frame from the current geometry at every step, and `-total_linear` keeps the frame of the geometry at the start of the calculation.
- `group_interface_materi_expansion_normal alpha`: thermal expansion of the interface in its thickness direction, per unit temperature. Only useful with a temperature calculation.
- `group_interface_damping d`: viscous damping on the relative velocity of the two sides.

An interface element is created by [control_mesh_convert](control_mesh_convert.md) from a line or a face element, or by [control_mesh_generate_interface](control_mesh_generate_interface.md). In 2D the interface element is a `-quad4` with side 1 on the first two nodes and side 2 on the last two, or a `-quad6` with three nodes per side. In 3D it is a `-prism6`, `-hex8`, `-hex18` or `-prism12`, again with the first half of the nodes on side 1. Any other element type in an interface group stops the run with an input error: convert it first.

The stress of a closed interface accumulates the normal strain of the steps that end closed. The free travel of an open gap never builds stress, so the stress after a gap closes is the stiffness times the penetration of the closed steps only.

## Syntax

```
group_interface <group> -yes
```

The record is indexed by an element group and holds one value. It has no other parameters; the behaviour of the group is set by the records that follow it.

## Parameters

| Parameter | Meaning |
|---|---|
| `group` | Element group number; this is the index of the record. |
| `-yes` | Marks the group as an interface group. |

The records of an interface group:

| Record | Values | Meaning |
|---|---|---|
| `group_interface_materi_elasti_stiffness` | `kn kt,first [kt,second]` | Elastic stiffness in normal and tangential direction. Two values are enough in 2D. |
| `group_interface_gap` | `gap` | Gap between the sides; closed when the accumulated normal strain is at or below it. Default 0. |
| `group_interface_materi_residual_stiffness` | `factor` | Stiffness fraction while the interface is open. Default 0.01. |
| `group_interface_materi_plasti_tension_direct` | `limit` | Tension limit on the total normal force. |
| `group_interface_materi_plasti_mohr_coul_direct` | `phi c phi_flow` | Friction angle, cohesion and dilatancy angle in radians. Active by its presence. |
| `group_interface_materi_memory` | `-updated_linear` or `-total_linear` | Frame of the interface: current or start geometry. Default `-updated_linear`. |
| `group_interface_materi_expansion_normal` | `alpha` | Thermal expansion in the thickness direction per unit temperature. |
| `group_interface_damping` | `d` | Viscous damping on the relative velocity. |

## Example

One `-quad4` interface element in 2D, held at side 1 and pushed by 1e-3 at side 2 in one second, with an elastic stiffness of 1000 in the normal direction and 500 in the tangential direction and the default gap of 0. The interface closes, the normal strain is -0.001 at both integration points, and the normal stress is -1 = 1000 times -0.001.

```tochnog
echo -no
number_of_space_dimensions 2
materi_velocity
materi_displacement
materi_stress
end_initia
node 1 0 0
node 2 1 0
node 3 0 0
node 4 1 0
element 1 -quad4 1 2 3 4
group_type 0 -materi
group_interface 0 -yes
group_interface_materi_elasti_stiffness 0 1000. 500.
bounda_dof 10 -ra 1 2 -ra -velx -vely
bounda_time 10 0.
bounda_dof 20 -ra 3 4 -ra -vely
bounda_time 20 -1.e-3
control_timestep 10 0.1 1.0
end_data
```

Look at the `element_interface_intpnt_stress` line of the `.dbs` file, `-1` in the normal direction at both points, and at the gap status, `-closed`:

```
element_interface_intpnt_stress  1  -1 0 -1 0
element_interface_intpnt_strain  1  -0.001 0 -0.001 0
element_interface_intpnt_gap_status  1  -closed -closed
element_interface_force_norm  1  -1 -1
```

The nodal force of the element is split over the two nodes of the side with the weight 0.5 of each pair: `node_rhside` holds -0.5 in the y direction at nodes 1 and 2.

## Output

An interface element writes per element, in the `.dbs` database:

| Record | Content |
|---|---|
| `element_interface_intpnt_stress` | Per integration point the normal stress and the shear stress, in the local frame. |
| `element_interface_intpnt_strain` | Per integration point the accumulated relative displacement in the normal direction, then in the tangential direction divided by two. |
| `element_interface_intpnt_strain_increment` | The same quantities for the last time step only. |
| `element_interface_strain_normal` | Per integration point the accumulated normal relative displacement that the gap, tension and friction rules use. |
| `element_interface_intpnt_direction` | Per integration point the normal and the two tangential directions. |
| `element_interface_intpnt_gap_status` | Per integration point `-closed` or `-opened`, from the gap rule. |
| `element_interface_intpnt_materi_tension_status` | Per integration point `-closed` or `-opened`, also reflecting an opening by the tension limit. |
| `element_interface_force_norm`, `element_interface_force_tang`, `element_interface_force_tang2` | The stored history of the normal force and of the tangential forces per integration point. |
| `element_interface_stress_average`, `element_interface_strain_average` | The mean of the point values over the integration points. |

The two average records have a second name: the database prints `element_interface_stress_average` and `element_interface_strain_average`, and the names `element_interface_intpnt_stress_average` and `element_interface_intpnt_strain_average` are accepted in an input file as well; see [element_interface_intpnt_stress_average](element_interface_intpnt_stress_average.md) and [element_interface_intpnt_strain_average](element_interface_intpnt_strain_average.md).

## Notes

- The element is calculated by `interface_element()` in `interface.cc`, which `elem()` in `elem.cc` calls for the elements of a group that has the `group_interface` record. The record itself is defined as `GROUP_INTERFACE` in `db_records.cc`: an integer record of the `GROUP_TYPE` class with one value.
- Side 1 is the first half of the node list of the element record, side 2 the second half. In 2D a `-quad4` holds nodes 1 and 2 on side 1 and nodes 3 and 4 on side 2.
- Each facing node pair is an integration point, with its own relative displacement and its own weight, so the two nodes of a pair are tied to each other and not to the whole opposite side. In 2D the weights are the Lobatto weights of the side: 1/2 and 1/2 for a `-quad4`, and 1/6, 4/6 and 1/6 for a `-quad6`. In 3D a `-hex8` and a `-prism6` spread the face evenly over their points, a `-hex18` uses the two-dimensional Lobatto weights, and a `-prism12` uses the seven points of the triangle rule.
- A `-bar2` in an interface group is treated as a degenerate 2D interface with a single node pair. Convert line, triangle and quadrilateral elements with [control_mesh_convert](control_mesh_convert.md) to get a proper interface element.
- The interface force and stiffness are integrated over the physical length in 2D and the physical area in 3D, so a stiffness of 1000 means 1000 per unit length or per unit area.
- The relative displacement is not divided by an interface thickness. An interface element between two blocks therefore behaves as a thin layer whose thickness is set by the stiffness.
- `control_reset_interface` resets the accumulated strains and stresses of the interface elements inside a geometry. `control_reset_interface_strain` resets the strains and keeps the stresses, so the interface keeps its load under a constant force. Both act once, before the first step of their control index.
- An interface group of a `-materi -groundflow` calculation is loaded on its faces by the pore pressure of each facing pair, open or closed; see [groundflow_pore_pressure_groups](groundflow_pore_pressure_groups.md).
- The other couplings of an interface group are [group_interface_condif_conductivity](group_interface_condif_conductivity.md), [group_interface_groundflow_capacity](group_interface_groundflow_capacity.md), [group_interface_groundflow_permeability](group_interface_groundflow_permeability.md) and [group_interface_groundflow_total_pressure_tension](group_interface_groundflow_total_pressure_tension.md).
- While the interface slides under Mohr-Coulomb friction, global iteration converges slowly; use enough iterations in `control_timestep_iterations`.

## Differences with the Professional version

- Sliding Mohr-Coulomb interface: the interface stress agrees, but the Professional converges slowly while the interface slides. On a block that slides with inertia this program gives the converged velocity with the default iterations, while the Professional needs many iterations to reach it (row `C61` in `DIVERGENCES-PROFESSIONAL.md`).
- Mohr-Coulomb dilatancy combined with a gap: the gap rule uses the normal strain without the dilatant opening here, so a compressed dilating interface stays closed for any gap; the Professional result depends on the gap of a compressed interface (row `C89`).
- Strain output records: the accumulated `element_interface_intpnt_strain` and its average are the same as in the Professional; this program also writes `element_interface_intpnt_strain_increment` with the values of the last step, which the Professional does not write (row `INTERFACE-STRAIN-INCREMENT`).
- `interface_gap_apply`: this program implements it, the Professional rejects it (row `IFACE-GAP-APPLY`).

## See also

- [element_interface_intpnt_direction](element_interface_intpnt_direction.md)
- [group_interface_tangential_reference_point](group_interface_tangential_reference_point.md)
- [group_interface_materi_expansion_normal](group_interface_materi_expansion_normal.md)
- [interface_gap_apply](interface_gap_apply.md)
- [control_mesh_convert](control_mesh_convert.md)
- [control_mesh_generate_interface](control_mesh_generate_interface.md)
